#include <gsl/gsl_errno.h>
#include <gsl/gsl_roots.h>

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <string>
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

enum class BracketedFunctionValueStatus {
  Converged,
  InvalidBracket,
  NonFiniteValue,
  Stagnated,
  MaxIterations
};

struct BracketedFunctionValueResult {
  BracketedFunctionValueStatus status =
      BracketedFunctionValueStatus::MaxIterations;
  Real x = std::numeric_limits<Real>::quiet_NaN();
  Real fx = std::numeric_limits<Real>::quiet_NaN();
  Real lower = std::numeric_limits<Real>::quiet_NaN();
  Real upper = std::numeric_limits<Real>::quiet_NaN();
  Real minimumEvaluatedParameter = std::numeric_limits<Real>::infinity();
  Real maximumEvaluatedParameter = -std::numeric_limits<Real>::infinity();
  int iterations = 0;
  int functionEvaluations = 0;
  int secantSteps = 0;
  int bisectionSteps = 0;

  [[nodiscard]] bool converged() const noexcept {
    return status == BracketedFunctionValueStatus::Converged;
  }
};

struct LibraryBrentResult {
  bool converged = false;
  int gslStatus = GSL_CONTINUE;
  Real x = std::numeric_limits<Real>::quiet_NaN();
  Real fx = std::numeric_limits<Real>::quiet_NaN();
  Real lower = std::numeric_limits<Real>::quiet_NaN();
  Real upper = std::numeric_limits<Real>::quiet_NaN();
  Real minimumEvaluatedParameter = std::numeric_limits<Real>::infinity();
  Real maximumEvaluatedParameter = -std::numeric_limits<Real>::infinity();
  int iterations = 0;
  int functionEvaluations = 0;
  int residualEvaluations = 0;
  std::string solverName;
};

template <class Function>
struct GslFunctionContext {
  const Function* function = nullptr;
  LibraryBrentResult* result = nullptr;

  static double evaluate(double parameter, void* rawContext) {
    auto* context = static_cast<GslFunctionContext*>(rawContext);
    context->result->minimumEvaluatedParameter =
        std::min(context->result->minimumEvaluatedParameter, parameter);
    context->result->maximumEvaluatedParameter =
        std::max(context->result->maximumEvaluatedParameter, parameter);
    ++context->result->functionEvaluations;
    return (*context->function)(parameter);
  }
};

template <class Function>
LibraryBrentResult solveWithGslBrent(const Function& function, Real lower,
                                     Real upper, Real residualTolerance,
                                     int maxIterations = 100) {
  REQUIRE(lower < upper);
  REQUIRE(residualTolerance >= 0);
  REQUIRE(maxIterations >= 0);

  LibraryBrentResult result;
  result.lower = lower;
  result.upper = upper;
  GslFunctionContext<Function> context{&function, &result};
  gsl_function gslFunction;
  gslFunction.function = &GslFunctionContext<Function>::evaluate;
  gslFunction.params = &context;

  gsl_root_fsolver* solver = gsl_root_fsolver_alloc(gsl_root_fsolver_brent);
  REQUIRE(solver != nullptr);
  result.solverName = gsl_root_fsolver_name(solver);
  result.gslStatus = gsl_root_fsolver_set(solver, &gslFunction, lower, upper);
  if (result.gslStatus != GSL_SUCCESS) {
    gsl_root_fsolver_free(solver);
    return result;
  }

  for (int iteration = 1; iteration <= maxIterations; ++iteration) {
    result.gslStatus = gsl_root_fsolver_iterate(solver);
    if (result.gslStatus != GSL_SUCCESS) break;
    result.iterations = iteration;
    result.x = gsl_root_fsolver_root(solver);
    result.lower = gsl_root_fsolver_x_lower(solver);
    result.upper = gsl_root_fsolver_x_upper(solver);
    result.fx = GslFunctionContext<Function>::evaluate(result.x, &context);
    ++result.residualEvaluations;
    if (!std::isfinite(result.fx)) {
      result.gslStatus = GSL_EBADFUNC;
      break;
    }
    if (std::abs(result.fx) <= residualTolerance) {
      result.gslStatus = GSL_SUCCESS;
      result.converged = true;
      break;
    }
    result.gslStatus = GSL_CONTINUE;
  }
  gsl_root_fsolver_free(solver);
  return result;
}

template <class Function>
BracketedFunctionValueResult safeguardedBracketedSecant(
    const Function& function, Real lower, Real upper, Real residualTolerance,
    int maxIterations = 100, Real endpointGuardFraction = 0.1) {
  REQUIRE(lower < upper);
  REQUIRE(residualTolerance >= 0);
  REQUIRE(maxIterations >= 0);
  REQUIRE(endpointGuardFraction >= 0);
  REQUIRE(endpointGuardFraction < 0.5);

  BracketedFunctionValueResult result;
  result.lower = lower;
  result.upper = upper;
  auto evaluate = [&](Real parameter) {
    result.minimumEvaluatedParameter =
        std::min(result.minimumEvaluatedParameter, parameter);
    result.maximumEvaluatedParameter =
        std::max(result.maximumEvaluatedParameter, parameter);
    ++result.functionEvaluations;
    return function(parameter);
  };

  Real lowerValue = evaluate(lower);
  Real upperValue = evaluate(upper);
  if (!std::isfinite(lowerValue) || !std::isfinite(upperValue)) {
    result.status = BracketedFunctionValueStatus::NonFiniteValue;
    return result;
  }
  if (std::abs(lowerValue) <= residualTolerance) {
    result.status = BracketedFunctionValueStatus::Converged;
    result.x = lower;
    result.fx = lowerValue;
    return result;
  }
  if (std::abs(upperValue) <= residualTolerance) {
    result.status = BracketedFunctionValueStatus::Converged;
    result.x = upper;
    result.fx = upperValue;
    return result;
  }
  if (std::signbit(lowerValue) == std::signbit(upperValue)) {
    result.status = BracketedFunctionValueStatus::InvalidBracket;
    return result;
  }

  for (int iteration = 1; iteration <= maxIterations; ++iteration) {
    const Real width = upper - lower;
    const Real denominator = upperValue - lowerValue;
    Real candidate = upper - upperValue * width / denominator;
    const Real guardedLower = lower + endpointGuardFraction * width;
    const Real guardedUpper = upper - endpointGuardFraction * width;
    const bool useBisection = !std::isfinite(candidate) ||
                              candidate <= guardedLower ||
                              candidate >= guardedUpper;
    if (useBisection) {
      candidate = lower + width / 2;
      ++result.bisectionSteps;
    } else {
      ++result.secantSteps;
    }
    if (!(candidate > lower && candidate < upper)) {
      result.status = BracketedFunctionValueStatus::Stagnated;
      result.lower = lower;
      result.upper = upper;
      return result;
    }

    const Real candidateValue = evaluate(candidate);
    result.x = candidate;
    result.fx = candidateValue;
    result.iterations = iteration;
    if (!std::isfinite(candidateValue)) {
      result.status = BracketedFunctionValueStatus::NonFiniteValue;
      return result;
    }
    if (std::abs(candidateValue) <= residualTolerance) {
      result.status = BracketedFunctionValueStatus::Converged;
      result.lower = lower;
      result.upper = upper;
      return result;
    }

    if (std::signbit(lowerValue) != std::signbit(candidateValue)) {
      upper = candidate;
      upperValue = candidateValue;
    } else {
      lower = candidate;
      lowerValue = candidateValue;
    }
    result.lower = lower;
    result.upper = upper;
  }

  result.status = BracketedFunctionValueStatus::MaxIterations;
  return result;
}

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

TEST_CASE("Fixed sampling can hide root pairs and visible-root competition",
          "[RootFinding][SeedLocalization][SamplingBoundary]") {
  constexpr Real hiddenRoot0 = 0.5001;
  constexpr Real hiddenRoot1 = 0.5002;
  const auto hiddenPair = [](Real parameter) {
    return (parameter - hiddenRoot0) * (parameter - hiddenRoot1);
  };
  const auto pairSeed = selectFunctionValueSeed(hiddenPair, 0, 1, 8, 3);
  INFO("hidden-pair seed kind="
       << static_cast<int>(pairSeed.kind) << ", localized interval=["
       << pairSeed.localizedLower << "," << pairSeed.localizedUpper << "]");
  REQUIRE(pairSeed.kind == FunctionValueSeedKind::SameSideDescent);
  REQUIRE(pairSeed.localizedLower < hiddenRoot0);
  REQUIRE(pairSeed.localizedUpper > hiddenRoot1);
  REQUIRE(pairSeed.localizedUpper - pairSeed.localizedLower >
          hiddenRoot1 - hiddenRoot0);

  constexpr Real visibleRoot = 0.9137;
  const auto competingRoots = [](Real parameter) {
    return (parameter - hiddenRoot0) * (parameter - hiddenRoot1) *
           (parameter - visibleRoot);
  };
  const auto visibleSeed = selectFunctionValueSeed(competingRoots, 0, 1, 8, 3);
  REQUIRE(visibleSeed.kind == FunctionValueSeedKind::UniqueSignChange);
  REQUIRE(visibleSeed.x0 > 0.8);
  REQUIRE(visibleSeed.x0 < visibleRoot);
  REQUIRE(visibleSeed.x1 > visibleRoot);

  const auto visibleResult = safeguardedBracketedSecant(
      competingRoots, visibleSeed.x0, visibleSeed.x1, 1e-14, 100);
  REQUIRE(visibleResult.converged());
  REQUIRE(std::abs(visibleResult.x - visibleRoot) <= 1e-10);
  REQUIRE(visibleResult.minimumEvaluatedParameter >= visibleSeed.x0);
  REQUIRE(visibleResult.maximumEvaluatedParameter <= visibleSeed.x1);
}

TEST_CASE("Flat valleys and nearly equal values retain explicit failures",
          "[RootFinding][SeedLocalization][FinitePrecisionBoundary]") {
  constexpr Real center = 0.5;
  constexpr Real halfWidth = 0.03;
  constexpr Real minimum = 1e-6;
  const auto positivePlateau = [](Real parameter) {
    const Real outsideDistance =
        std::max<Real>(0, std::abs(parameter - center) - halfWidth);
    return minimum + outsideDistance * outsideDistance;
  };
  const auto plateauSeed = selectFunctionValueSeed(positivePlateau, 0, 1, 8, 3);
  REQUIRE(plateauSeed.kind == FunctionValueSeedKind::NoCandidate);

  constexpr Real doubleRoot = 0.375;
  const auto nearlySymmetricDoubleRoot = shiftedMonomial(doubleRoot, 2);
  ScalarRootOptions options;
  options.residualTolerance = 1e-30;
  options.secantDenominatorTolerance = 1e-14;
  options.maxIterations = 100;
  options.enforceDomain = true;
  options.lowerBound = 0;
  options.upperBound = 1;
  const auto denominatorFailure =
      secantResult(nearlySymmetricDoubleRoot, doubleRoot - 0.1,
                   doubleRoot + 0.1 + 1e-14, options);
  REQUIRE(denominatorFailure.status ==
          ScalarRootStatus::SecantDenominatorTooSmall);
}

TEST_CASE("Bracket protection preserves the domain for sign-changing roots",
          "[RootFinding][SeedLocalization][BracketProtection]") {
  const Polynomial<4, Real> recordedOvershoot{
      -1.44800046752990851928e-06, 0.0155187050594431663608,
      -14.0574862296960070296, 276.565767559580990564};
  constexpr Real lowerBound = 0;
  constexpr Real upperBound = 0.000561269596850459120616;
  constexpr Real referenceRoot = 0.000102873946068592325145;
  const auto recordedSeed =
      selectFunctionValueSeed(recordedOvershoot, lowerBound, upperBound, 8, 3);
  REQUIRE(recordedSeed.kind == FunctionValueSeedKind::UniqueSignChange);
  const auto recordedResult = safeguardedBracketedSecant(
      recordedOvershoot, recordedSeed.x0, recordedSeed.x1, 2e-16, 100);
  INFO("recorded protected steps: secant=" << recordedResult.secantSteps
                                           << ", bisection="
                                           << recordedResult.bisectionSteps);
  REQUIRE(recordedResult.converged());
  REQUIRE(std::abs(recordedResult.x - referenceRoot) <= 1e-14);
  REQUIRE(recordedResult.minimumEvaluatedParameter >= lowerBound);
  REQUIRE(recordedResult.maximumEvaluatedParameter <= upperBound);

  constexpr Real oddRoot = 0.373123;
  const auto oddMultipleRoot = shiftedMonomial(oddRoot, 3);
  const auto oddResult =
      safeguardedBracketedSecant(oddMultipleRoot, 0.1, 0.8, 1e-18, 200);
  INFO("odd-root protected steps: secant="
       << oddResult.secantSteps << ", bisection=" << oddResult.bisectionSteps);
  REQUIRE(oddResult.converged());
  REQUIRE(oddResult.secantSteps > 0);
  REQUIRE(oddResult.bisectionSteps > 0);
  REQUIRE(oddResult.minimumEvaluatedParameter >= 0.1);
  REQUIRE(oddResult.maximumEvaluatedParameter <= 0.8);

  const auto evenMultipleRoot = shiftedMonomial(oddRoot, 2);
  const auto invalidEvenBracket =
      safeguardedBracketedSecant(evenMultipleRoot, 0.1, 0.8, 1e-18, 200);
  REQUIRE(invalidEvenBracket.status ==
          BracketedFunctionValueStatus::InvalidBracket);
}

TEST_CASE("Root-pair visibility depends on separation and sampling depth",
          "[RootFinding][SeedLocalization][ResolutionSweep]") {
  constexpr Real leftRoot = 0.5001;
  const std::vector<Real> separations{1e-5, 3e-5, 1e-4, 3e-4, 1e-3,
                                      3e-3, 1e-2, 3e-2, 1e-1};
  const std::vector<int> expectedResolvedCounts{0, 1, 3, 4, 5, 8, 8};

  for (int refinementRounds = 0; refinementRounds <= 6; ++refinementRounds) {
    int resolvedCounts = 0;
    std::string classifications;
    for (const Real separation : separations) {
      const Real rightRoot = leftRoot + separation;
      const auto rootPair = [=](Real parameter) {
        return (parameter - leftRoot) * (parameter - rightRoot);
      };
      const auto seed =
          selectFunctionValueSeed(rootPair, 0, 1, 8, refinementRounds);
      REQUIRE((seed.kind == FunctionValueSeedKind::Ambiguous ||
               seed.kind == FunctionValueSeedKind::SameSideDescent));
      const bool resolved = seed.kind == FunctionValueSeedKind::Ambiguous;
      resolvedCounts += resolved;
      classifications += resolved ? 'A' : 'D';
    }
    INFO("refinement rounds=" << refinementRounds
                              << ", classifications=" << classifications);
    REQUIRE(resolvedCounts == expectedResolvedCounts[refinementRounds]);
  }
}

TEST_CASE("Root-pair visibility is stressed across grid counts and phases",
          "[RootFinding][SeedLocalization][PhaseGridSweep]") {
  const std::vector<int> gridCells{4, 8, 16};
  const std::vector<Real> phases{0.13, 0.31, 0.47, 0.68, 0.89};
  const std::vector<Real> separations{1.1e-5, 2.9e-5, 9.7e-5, 2.9e-4,
                                      9.7e-4, 2.9e-3, 9.7e-3, 2.9e-2};
  const std::vector<std::vector<int>> expectedAmbiguousCounts{
      {1, 3, 4, 5, 11, 13},
      {1, 7, 14, 20, 22, 29},
      {3, 11, 23, 29, 39, 40},
  };

  for (std::size_t gridIndex = 0; gridIndex < gridCells.size(); ++gridIndex) {
    for (int refinementRounds = 0; refinementRounds <= 5; ++refinementRounds) {
      int ambiguousCount = 0;
      std::string classifications;
      for (const Real phase : phases) {
        const Real leftRoot = 0.5 + phase / gridCells[gridIndex];
        for (const Real separation : separations) {
          const Real rightRoot = leftRoot + separation;
          const auto rootPair = [=](Real parameter) {
            return (parameter - leftRoot) * (parameter - rightRoot);
          };
          const auto seed = selectFunctionValueSeed(
              rootPair, 0, 1, gridCells[gridIndex], refinementRounds);
          REQUIRE((seed.kind == FunctionValueSeedKind::Ambiguous ||
                   seed.kind == FunctionValueSeedKind::SameSideDescent));
          const bool ambiguous = seed.kind == FunctionValueSeedKind::Ambiguous;
          ambiguousCount += ambiguous;
          classifications += ambiguous ? 'A' : 'D';
        }
      }
      INFO("grid cells=" << gridCells[gridIndex]
                         << ", refinement rounds=" << refinementRounds
                         << ", classifications=" << classifications);
      REQUIRE(ambiguousCount ==
              expectedAmbiguousCounts[gridIndex][refinementRounds]);
    }
  }
}

TEST_CASE("GSL Brent supplies a standard sign-changing bracket baseline",
          "[RootFinding][SeedLocalization][GslBrent]") {
  const Polynomial<4, Real> recordedOvershoot{
      -1.44800046752990851928e-06, 0.0155187050594431663608,
      -14.0574862296960070296, 276.565767559580990564};
  constexpr Real lowerBound = 0;
  constexpr Real upperBound = 0.000561269596850459120616;
  constexpr Real referenceRoot = 0.000102873946068592325145;
  const auto seed =
      selectFunctionValueSeed(recordedOvershoot, lowerBound, upperBound, 8, 3);
  REQUIRE(seed.kind == FunctionValueSeedKind::UniqueSignChange);

  const auto fullBracketProtected = safeguardedBracketedSecant(
      recordedOvershoot, lowerBound, upperBound, 2e-16, 200);
  const auto fullBracketGsl =
      solveWithGslBrent(recordedOvershoot, lowerBound, upperBound, 2e-16, 200);
  INFO("full-bracket protected/GSL iterations="
       << fullBracketProtected.iterations << "/" << fullBracketGsl.iterations
       << ", solver f-evals=" << fullBracketProtected.functionEvaluations << "/"
       << fullBracketGsl.functionEvaluations -
              fullBracketGsl.residualEvaluations
       << std::setprecision(17)
       << ", protected x/error/residual=" << fullBracketProtected.x << "/"
       << std::abs(fullBracketProtected.x - referenceRoot) << "/"
       << std::abs(fullBracketProtected.fx) << ", GSL x/error/residual="
       << fullBracketGsl.x << "/" << std::abs(fullBracketGsl.x - referenceRoot)
       << "/" << std::abs(fullBracketGsl.fx));
  REQUIRE(fullBracketProtected.converged());
  REQUIRE(fullBracketGsl.converged);
  REQUIRE(std::abs(fullBracketProtected.fx) <= 2e-16);
  REQUIRE(std::abs(fullBracketGsl.fx) <= 2e-16);
  REQUIRE(std::abs(fullBracketProtected.x - referenceRoot) <= 2e-14);
  REQUIRE(std::abs(fullBracketGsl.x - referenceRoot) <= 1e-14);
  REQUIRE(fullBracketProtected.minimumEvaluatedParameter >= lowerBound);
  REQUIRE(fullBracketProtected.maximumEvaluatedParameter <= upperBound);
  REQUIRE(fullBracketGsl.minimumEvaluatedParameter >= lowerBound);
  REQUIRE(fullBracketGsl.maximumEvaluatedParameter <= upperBound);

  ScalarRootOptions options;
  options.residualTolerance = 2e-16;
  options.maxIterations = 200;
  options.enforceDomain = true;
  options.lowerBound = lowerBound;
  options.upperBound = upperBound;
  const auto rawSecant =
      secantRootResult(recordedOvershoot, seed.x0, seed.x1, options);
  const auto protectedSecant = safeguardedBracketedSecant(
      recordedOvershoot, seed.x0, seed.x1, options.residualTolerance, 200);
  const auto gslBrent = solveWithGslBrent(recordedOvershoot, seed.x0, seed.x1,
                                          options.residualTolerance, 200);
  const auto derivative = recordedOvershoot.der();
  const auto newton = backtrackingNewtonResult(
      recordedOvershoot, derivative, (seed.x0 + seed.x1) / 2, options);

  INFO("solver=" << gslBrent.solverName << ", raw secant f-evals="
                 << rawSecant.functionEvaluations << ", protected f-evals="
                 << protectedSecant.functionEvaluations
                 << ", GSL wrapper f-evals=" << gslBrent.functionEvaluations
                 << ", Newton f/df-evals=" << newton.functionEvaluations << "/"
                 << newton.derivativeEvaluations);
  REQUIRE(rawSecant.converged());
  REQUIRE(protectedSecant.converged());
  REQUIRE(gslBrent.converged);
  REQUIRE(newton.converged());
  REQUIRE(std::abs(rawSecant.x - referenceRoot) <= 1e-14);
  REQUIRE(std::abs(protectedSecant.x - referenceRoot) <= 1e-14);
  REQUIRE(std::abs(gslBrent.x - referenceRoot) <= 1e-14);
  REQUIRE(std::abs(newton.x - referenceRoot) <= 1e-14);
  REQUIRE(gslBrent.minimumEvaluatedParameter >= seed.x0);
  REQUIRE(gslBrent.maximumEvaluatedParameter <= seed.x1);

  constexpr Real oddRoot = 0.373123;
  const auto oddMultipleRoot = shiftedMonomial(oddRoot, 3);
  ScalarRootOptions oddOptions;
  oddOptions.residualTolerance = 1e-18;
  oddOptions.maxIterations = 200;
  oddOptions.enforceDomain = true;
  oddOptions.lowerBound = 0.1;
  oddOptions.upperBound = 0.8;
  const auto oddRawSecant = secantResult(oddMultipleRoot, 0.1, 0.8, oddOptions);
  const auto oddProtected =
      safeguardedBracketedSecant(oddMultipleRoot, 0.1, 0.8, 1e-18, 200);
  const auto oddBrent =
      solveWithGslBrent(oddMultipleRoot, 0.1, 0.8, 1e-18, 200);
  const auto oddDerivative = [=](Real parameter) {
    const Real error = parameter - oddRoot;
    return 3 * error * error;
  };
  const auto oddNewton = backtrackingNewtonResult(
      oddMultipleRoot, oddDerivative, 0.45, oddOptions);
  INFO("odd-root raw/protected/GSL iterations="
       << oddRawSecant.iterations << "/" << oddProtected.iterations << "/"
       << oddBrent.iterations
       << ", f-evals=" << oddRawSecant.functionEvaluations << "/"
       << oddProtected.functionEvaluations << "/"
       << oddBrent.functionEvaluations - oddBrent.residualEvaluations << " (+"
       << oddBrent.residualEvaluations
       << " wrapper residual checks), Newton f/df-evals="
       << oddNewton.functionEvaluations << "/"
       << oddNewton.derivativeEvaluations);
  REQUIRE(oddRawSecant.converged());
  REQUIRE(oddProtected.converged());
  REQUIRE(oddBrent.converged);
  REQUIRE(oddNewton.converged());
  REQUIRE(oddBrent.minimumEvaluatedParameter >= 0.1);
  REQUIRE(oddBrent.maximumEvaluatedParameter <= 0.8);

  const auto evenMultipleRoot = shiftedMonomial(oddRoot, 2);
  REQUIRE(std::signbit(evenMultipleRoot(0.1)) ==
          std::signbit(evenMultipleRoot(0.8)));
}
