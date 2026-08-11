#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

#include "Core/Polynomial.h"
#include "Core/RootFinding.h"
#include "testHeader.h"

namespace {
enum class FunctionValueSeedKind {
  ExactSample,
  UniqueSignChange,
  SameSideDescent,
  NoCandidate,
  Ambiguous
};

struct FunctionValueSeed {
  FunctionValueSeedKind kind = FunctionValueSeedKind::NoCandidate;
  Real x0 = std::numeric_limits<Real>::quiet_NaN();
  Real x1 = std::numeric_limits<Real>::quiet_NaN();
  Real localizedLower = std::numeric_limits<Real>::quiet_NaN();
  Real localizedUpper = std::numeric_limits<Real>::quiet_NaN();
  Real minimumAbsoluteValue = std::numeric_limits<Real>::infinity();
  int functionEvaluations = 0;
};

template <class Function>
FunctionValueSeed selectFunctionValueSeed(const Function& function, Real lower,
                                          Real upper, int gridCells = 8,
                                          int refinementRounds = 3,
                                          Real exactTolerance = 0) {
  REQUIRE(lower < upper);
  REQUIRE(gridCells >= 4);
  REQUIRE(refinementRounds >= 0);
  FunctionValueSeed result;

  bool refiningSignChange = false;
  for (int refinement = 0; refinement <= refinementRounds; ++refinement) {
    std::vector<Real> parameters(gridCells + 1);
    std::vector<Real> values(gridCells + 1);
    std::vector<Real> absoluteValues(gridCells + 1);
    const Real step = (upper - lower) / gridCells;
    for (int index = 0; index <= gridCells; ++index) {
      parameters[index] = lower + index * step;
      values[index] = function(parameters[index]);
      absoluteValues[index] = std::abs(values[index]);
      ++result.functionEvaluations;
      if (!std::isfinite(values[index])) {
        result.kind = FunctionValueSeedKind::NoCandidate;
        return result;
      }
    }

    const Real minimumAbsoluteValue =
        *std::min_element(absoluteValues.begin(), absoluteValues.end());
    result.minimumAbsoluteValue =
        std::min(result.minimumAbsoluteValue, minimumAbsoluteValue);

    std::vector<int> exactSamples;
    for (int index = 0; index <= gridCells; ++index) {
      if (absoluteValues[index] <= exactTolerance)
        exactSamples.push_back(index);
    }
    if (exactSamples.size() > 1) {
      result.kind = FunctionValueSeedKind::Ambiguous;
      return result;
    }
    if (exactSamples.size() == 1) {
      const Real exactParameter = parameters[exactSamples.front()];
      result.kind = FunctionValueSeedKind::ExactSample;
      result.x0 = exactParameter;
      result.x1 = exactParameter;
      result.localizedLower = exactParameter;
      result.localizedUpper = exactParameter;
      result.minimumAbsoluteValue = absoluteValues[exactSamples.front()];
      return result;
    }

    std::vector<int> signChangeCells;
    for (int index = 0; index < gridCells; ++index) {
      if (std::signbit(values[index]) != std::signbit(values[index + 1]))
        signChangeCells.push_back(index);
    }
    if (signChangeCells.size() > 1) {
      result.kind = FunctionValueSeedKind::Ambiguous;
      return result;
    }
    if (signChangeCells.size() == 1) {
      const int cell = signChangeCells.front();
      refiningSignChange = true;
      if (refinement == refinementRounds) {
        result.kind = FunctionValueSeedKind::UniqueSignChange;
        result.x0 = parameters[cell];
        result.x1 = parameters[cell + 1];
        result.localizedLower = result.x0;
        result.localizedUpper = result.x1;
        return result;
      }
      lower = parameters[cell];
      upper = parameters[cell + 1];
      continue;
    }
    if (refiningSignChange) {
      result.kind = FunctionValueSeedKind::NoCandidate;
      return result;
    }

    std::vector<int> localMinima;
    for (int index = 1; index < gridCells; ++index) {
      if (absoluteValues[index] < absoluteValues[index - 1] &&
          absoluteValues[index] < absoluteValues[index + 1])
        localMinima.push_back(index);
    }
    if (localMinima.size() > 1) {
      result.kind = FunctionValueSeedKind::Ambiguous;
      return result;
    }
    if (localMinima.empty()) {
      result.kind = FunctionValueSeedKind::NoCandidate;
      return result;
    }

    const int minimum = localMinima.front();
    if (refinement < refinementRounds) {
      lower = parameters[minimum - 1];
      upper = parameters[minimum + 1];
      continue;
    }

    struct PairCandidate {
      Real outer;
      Real inner;
      Real innerAbsoluteValue;
    };
    std::vector<PairCandidate> pairs;
    if (minimum >= 2 &&
        absoluteValues[minimum - 1] < absoluteValues[minimum - 2]) {
      pairs.push_back(PairCandidate{parameters[minimum - 2],
                                    parameters[minimum - 1],
                                    absoluteValues[minimum - 1]});
    }
    if (minimum + 2 <= gridCells &&
        absoluteValues[minimum + 1] < absoluteValues[minimum + 2]) {
      pairs.push_back(PairCandidate{parameters[minimum + 2],
                                    parameters[minimum + 1],
                                    absoluteValues[minimum + 1]});
    }
    if (pairs.empty()) {
      result.kind = FunctionValueSeedKind::NoCandidate;
      return result;
    }
    const auto selected = std::min_element(
        pairs.begin(), pairs.end(), [](const auto& lhs, const auto& rhs) {
          return lhs.innerAbsoluteValue < rhs.innerAbsoluteValue;
        });
    result.kind = FunctionValueSeedKind::SameSideDescent;
    result.x0 = selected->outer;
    result.x1 = selected->inner;
    result.localizedLower = lower;
    result.localizedUpper = upper;
    return result;
  }
  return result;
}

auto shiftedMonomial(Real root, int multiplicity) {
  return
      [=](Real parameter) { return std::pow(parameter - root, multiplicity); };
}
}  // namespace

TEST_CASE("Function-value localization repairs the recorded endpoint overshoot",
          "[RootFinding][SeedLocalization][RecordedOvershoot]") {
  const Polynomial<4, Real> polynomial{
      -1.44800046752990851928e-06, 0.0155187050594431663608,
      -14.0574862296960070296, 276.565767559580990564};
  constexpr Real lowerBound = 0;
  constexpr Real upperBound = 0.000561269596850459120616;
  constexpr Real referenceRoot = 0.000102873946068592325145;

  ScalarRootOptions options;
  options.residualTolerance = 2e-16;
  options.maxIterations = 200;
  options.enforceDomain = true;
  options.lowerBound = lowerBound;
  options.upperBound = upperBound;
  const auto endpoints =
      secantRootResult(polynomial, lowerBound, upperBound, options);
  REQUIRE(endpoints.status == ScalarRootStatus::OutsideDomain);

  const auto seed =
      selectFunctionValueSeed(polynomial, lowerBound, upperBound, 8, 3);
  REQUIRE(seed.kind == FunctionValueSeedKind::UniqueSignChange);
  REQUIRE(seed.x0 >= lowerBound);
  REQUIRE(seed.x1 <= upperBound);
  REQUIRE(seed.x1 - seed.x0 < (upperBound - lowerBound) / 1000);

  const auto localized =
      secantRootResult(polynomial, seed.x0, seed.x1, options);
  INFO("seed=[" << seed.x0 << "," << seed.x1
                << "], evaluations=" << seed.functionEvaluations
                << ", iterations=" << localized.iterations);
  REQUIRE(localized.converged());
  REQUIRE(localized.status != ScalarRootStatus::OutsideDomain);
  REQUIRE(std::abs(localized.x - referenceRoot) <= 1e-14);
}

TEST_CASE("Function-value localization selects same-side multiple-root seeds",
          "[RootFinding][SeedLocalization][MultipleRoot]") {
  constexpr Real root = 0.373123;
  for (const int multiplicity : {2, 4}) {
    const auto function = shiftedMonomial(root, multiplicity);
    const auto seed = selectFunctionValueSeed(function, 0, 1, 8, 3);
    INFO("multiplicity=" << multiplicity << ", seed=[" << seed.x0 << ","
                         << seed.x1
                         << "], minimum |f|=" << seed.minimumAbsoluteValue);
    REQUIRE(seed.kind == FunctionValueSeedKind::SameSideDescent);
    const Real error0 = seed.x0 - root;
    const Real error1 = seed.x1 - root;
    REQUIRE(error0 * error1 > 0);
    REQUIRE(std::abs(error1) < std::abs(error0));
    REQUIRE(error1 / error0 > 0);
    REQUIRE(error1 / error0 < 1);

    ScalarRootOptions options;
    options.residualTolerance = 1e-20;
    options.maxIterations = 300;
    options.enforceDomain = true;
    options.lowerBound = 0;
    options.upperBound = 1;
    const auto result = secantResult(function, seed.x0, seed.x1, options);
    REQUIRE(result.converged());
    REQUIRE(result.status != ScalarRootStatus::OutsideDomain);
  }
}

TEST_CASE("Function-value localization separates exact endpoints and ambiguity",
          "[RootFinding][SeedLocalization][Classification]") {
  const auto endpointRoot =
      selectFunctionValueSeed(shiftedMonomial(0, 2), 0, 1, 8, 3);
  REQUIRE(endpointRoot.kind == FunctionValueSeedKind::ExactSample);
  REQUIRE(endpointRoot.x0 == 0);
  REQUIRE(endpointRoot.x1 == 0);

  const auto twoSimpleRoots = [](Real parameter) {
    return (parameter - 0.25) * (parameter - 0.75);
  };
  const auto ambiguous = selectFunctionValueSeed(twoSimpleRoots, 0, 1, 16, 2);
  REQUIRE(ambiguous.kind == FunctionValueSeedKind::Ambiguous);

  const auto noCandidate = selectFunctionValueSeed(
      [](Real parameter) { return parameter + 1; }, 0, 1, 8, 3);
  REQUIRE(noCandidate.kind == FunctionValueSeedKind::NoCandidate);
}

TEST_CASE(
    "A function-value valley is a candidate rather than a root certificate",
    "[RootFinding][SeedLocalization][GeometricValidation]") {
  constexpr Real center = 0.373123;
  constexpr Real positiveMinimum = 1e-6;
  const auto noRoot = [](Real parameter) {
    const Real error = parameter - center;
    return error * error + positiveMinimum;
  };
  const auto seed = selectFunctionValueSeed(noRoot, 0, 1, 8, 3);
  REQUIRE(seed.kind == FunctionValueSeedKind::SameSideDescent);
  REQUIRE(seed.minimumAbsoluteValue >= positiveMinimum);
  REQUIRE_FALSE(seed.minimumAbsoluteValue <= 1e-12);

  ScalarRootOptions options;
  options.residualTolerance = 1e-12;
  options.maxIterations = 100;
  options.enforceDomain = true;
  options.lowerBound = 0;
  options.upperBound = 1;
  const auto result = secantResult(noRoot, seed.x0, seed.x1, options);
  REQUIRE_FALSE(result.converged());
}
