#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <numeric>
#include <ostream>
#include <string>
#include <vector>

#include "Core/Curve.h"
#include "Core/RootFinding.h"
#include "testHeader.h"

namespace {
constexpr Real contactParameter = 0.375;

template <int Order>
long double derivativeAt(const Polynomial<Order, Real>& polynomial,
                         int derivativeOrder, long double x) {
  long double value = 0;
  for (int degree = derivativeOrder; degree < Order; ++degree) {
    long double multiplier = 1;
    for (int factor = 0; factor < derivativeOrder; ++factor)
      multiplier *= degree - factor;
    value += static_cast<long double>(polynomial[degree]) * multiplier *
             std::pow(x, degree - derivativeOrder);
  }
  return value;
}

template <int Order>
void requireCoefficientProvenMultiplicity(
    const Polynomial<Order, Real>& polynomial, Real root, int multiplicity) {
  INFO("root=" << root << ", multiplicity=" << multiplicity);
  for (int derivativeOrder = 0; derivativeOrder < multiplicity;
       ++derivativeOrder) {
    INFO("vanishing derivative order=" << derivativeOrder);
    REQUIRE(std::abs(derivativeAt(polynomial, derivativeOrder, root)) <=
            1e-15L);
  }
  REQUIRE(std::abs(derivativeAt(polynomial, multiplicity, root)) >= 0.5L);
}

Curve<2, 4> graphCurve(const Polynomial<4, Real>& yPolynomial) {
  Polynomial<4, Point> segment;
  segment[0] = Point{0, yPolynomial[0]};
  segment[1] = Point{1, yPolynomial[1]};
  segment[2] = Point{0, yPolynomial[2]};
  segment[3] = Point{0, yPolynomial[3]};
  return Curve<2, 4>(segment, 1);
}

Polynomial<4, Real> simpleGap() {
  return Polynomial<4, Real>{-contactParameter, 1, 0, 0};
}

Polynomial<4, Real> tangentGap() {
  return Polynomial<4, Real>{contactParameter * contactParameter,
                             -2 * contactParameter, 1, 0};
}

Polynomial<4, Real> thirdOrderGap() {
  return Polynomial<4, Real>{
      -contactParameter * contactParameter * contactParameter,
      3 * contactParameter * contactParameter, -3 * contactParameter, 1};
}

Polynomial<4, Point> linearSegment(const Point& start, const Point& delta) {
  Polynomial<4, Point> segment;
  segment[0] = start;
  segment[1] = delta;
  segment[2] = Point{0, 0};
  segment[3] = Point{0, 0};
  return segment;
}

Curve<2, 4> branchSwitchTarget() {
  // A continuous three-piece arch.  For query points on y=0 near x=0,
  // the closest point switches between the lower endpoints of its two
  // vertical pieces; the top piece remains farther away.
  std::vector<Real> knots{0, 1, 2, 3};
  std::vector<Polynomial<4, Point>> segments{
      linearSegment(Point{-0.5, 0}, Point{0, 1}),
      linearSegment(Point{-0.5, 1}, Point{1, 0}),
      linearSegment(Point{0.5, 1}, Point{0, -1})};
  return Curve<2, 4>(std::move(knots), std::move(segments));
}

struct PiecewiseClosestPoint {
  Real halfSquaredDistance = std::numeric_limits<Real>::infinity();
  std::size_t piece = 0;
  Real localParameter = 0;
};

PiecewiseClosestPoint closestPointOnLinearPieces(const Curve<2, 4>& curve,
                                                 const Point& query) {
  PiecewiseClosestPoint result;
  const auto& knots = curve.getKnots();
  const auto& segments = curve.getPolys();
  for (std::size_t piece = 0; piece < segments.size(); ++piece) {
    const Real length = knots[piece + 1] - knots[piece];
    const Point start = segments[piece](0);
    const Point delta = segments[piece](length) - start;
    const Real denominator = dot(delta, delta);
    const Real fraction = std::max(
        Real{0}, std::min(Real{1}, dot(query - start, delta) / denominator));
    const Point difference = query - (start + delta * fraction);
    const Real halfSquaredDistance = 0.5 * dot(difference, difference);
    if (halfSquaredDistance < result.halfSquaredDistance) {
      result =
          PiecewiseClosestPoint{halfSquaredDistance, piece, fraction * length};
    }
  }
  return result;
}

Curve<2, 4> twoPieceGraph(Real firstSlope, Real secondSlope) {
  std::vector<Real> knots{0, 1, 2};
  std::vector<Polynomial<4, Point>> segments{
      linearSegment(Point{0, 0}, Point{1, firstSlope}),
      linearSegment(Point{1, firstSlope}, Point{1, secondSlope})};
  return Curve<2, 4>(std::move(knots), std::move(segments));
}

struct GeometryRootAcceptance {
  Real candidateIntervalWidth = std::numeric_limits<Real>::infinity();
  Real parameterTolerance = 0;
  Real geometricResidual = std::numeric_limits<Real>::infinity();
  Real geometricTolerance = 0;
  bool isolatedCandidate = false;
};

bool geometryAwareAccepts(const ScalarRootResult& result,
                          const GeometryRootAcceptance& evidence) {
  const bool smallRecordedStep =
      !result.trace.empty() &&
      std::abs(result.trace.back().step) <= evidence.parameterTolerance;
  const bool parameterSettled =
      evidence.candidateIntervalWidth <= evidence.parameterTolerance ||
      smallRecordedStep;
  return result.converged() && std::isfinite(result.x) &&
         std::isfinite(result.fx) && parameterSettled &&
         evidence.isolatedCandidate &&
         std::abs(evidence.geometricResidual) <= evidence.geometricTolerance;
}

Real decreasingPolynomialRoot(int evenMultiplicity, Real constant, Real lower,
                              Real upper) {
  const auto polynomial = [=](Real ratio) {
    return std::pow(ratio, evenMultiplicity) +
           std::pow(ratio, evenMultiplicity - 1) - constant;
  };
  Real lowerValue = polynomial(lower);
  Real upperValue = polynomial(upper);
  REQUIRE(lowerValue >= 0);
  REQUIRE(upperValue <= 0);
  if (lowerValue == 0) return lower;
  if (upperValue == 0) return upper;
  for (int iteration = 0; iteration < 100; ++iteration) {
    const Real middle = 0.5 * (lower + upper);
    const Real middleValue = polynomial(middle);
    if (middleValue > 0)
      lower = middle;
    else
      upper = middle;
  }
  return 0.5 * (lower + upper);
}

struct EvenModelRatioAssessment {
  bool reachesGenericConvergenceRegion = false;
  bool hitsExceptionalRatio = false;
  int modelIterations = 0;
  Real terminalRatio = std::numeric_limits<Real>::quiet_NaN();
};

EvenModelRatioAssessment assessEvenMonomialRatio(int evenMultiplicity,
                                                 Real initialRatio) {
  REQUIRE(evenMultiplicity >= 2);
  REQUIRE(evenMultiplicity % 2 == 0);
  const Real negativeFixedPoint =
      decreasingPolynomialRoot(evenMultiplicity, 1, -2, -1);
  const Real mapsToSymmetry =
      decreasingPolynomialRoot(evenMultiplicity, 2, -2, negativeFixedPoint);
  const auto approximatelyEqual = [](Real lhs, Real rhs) {
    return std::abs(lhs - rhs) <=
           1e-12 * std::max(Real{1}, std::max(std::abs(lhs), std::abs(rhs)));
  };
  const auto exceptional = [&](Real ratio) {
    return approximatelyEqual(ratio, -1) || approximatelyEqual(ratio, 0) ||
           approximatelyEqual(ratio, 1) ||
           approximatelyEqual(ratio, negativeFixedPoint) ||
           approximatelyEqual(ratio, mapsToSymmetry);
  };
  const auto inTransitionSet = [&](Real ratio) {
    return (ratio > mapsToSymmetry && ratio < negativeFixedPoint) ||
           (ratio > negativeFixedPoint && ratio < -1);
  };

  Real ratio = initialRatio;
  for (int iteration = 0; iteration < 100; ++iteration) {
    if (exceptional(ratio))
      return EvenModelRatioAssessment{false, true, iteration, ratio};
    if (!inTransitionSet(ratio))
      return EvenModelRatioAssessment{true, false, iteration, ratio};

    const Real denominator = 1 - std::pow(ratio, evenMultiplicity);
    if (denominator == 0)
      return EvenModelRatioAssessment{false, true, iteration, ratio};
    ratio = (1 - std::pow(ratio, evenMultiplicity - 1)) / denominator;
  }
  return EvenModelRatioAssessment{false, false, 100, ratio};
}

auto shiftedMonomial(Real root, int multiplicity) {
  return
      [=](Real parameter) { return std::pow(parameter - root, multiplicity); };
}

struct SecantBasinSummary {
  std::vector<int> convergedByRoot;
  int residualOnlySuccesses = 0;
  int outsideDomain = 0;
  int denominatorFailures = 0;
  int maxIterations = 0;
  int otherFailures = 0;

  [[nodiscard]] int total() const {
    return residualOnlySuccesses + outsideDomain + denominatorFailures +
           maxIterations + otherFailures +
           std::accumulate(convergedByRoot.begin(), convergedByRoot.end(), 0);
  }
};

SecantBasinSummary scanSecantBasins(const Polynomial<4, Real>& polynomial,
                                    const std::vector<Real>& roots,
                                    Real sampleLower, Real sampleUpper,
                                    Real domainLower, Real domainUpper,
                                    int sampleCount = 20,
                                    const std::string& caseId = "",
                                    Real targetRoot =
                                        std::numeric_limits<Real>::quiet_NaN(),
                                    std::ostream* csv = nullptr) {
  REQUIRE(sampleLower >= domainLower);
  REQUIRE(sampleUpper <= domainUpper);
  REQUIRE(sampleLower < sampleUpper);
  REQUIRE(sampleCount >= 2);

  ScalarRootOptions options;
  options.residualTolerance = 1e-14;
  options.maxIterations = 200;
  options.enforceDomain = true;
  options.lowerBound = domainLower;
  options.upperBound = domainUpper;

  std::vector<Real> samples;
  samples.reserve(sampleCount);
  const Real step = (sampleUpper - sampleLower) / sampleCount;
  for (int index = 0; index < sampleCount; ++index)
    samples.push_back(sampleLower + (index + 0.5) * step);

  SecantBasinSummary summary;
  summary.convergedByRoot.resize(roots.size());
  // The assignment radius is a test reporting tolerance, not a geometry-space
  // acceptance rule for a multiple root.
  constexpr Real rootAssignmentTolerance = 1e-6;
  for (int first = 0; first < sampleCount; ++first) {
    for (int second = 0; second < sampleCount; ++second) {
      if (first == second) continue;
      const auto result = secantRootResult(polynomial, samples[first],
                                           samples[second], options);
      std::string rootClass = "none";
      if (result.converged()) {
        const auto nearest = std::min_element(
            roots.begin(), roots.end(), [&](Real lhs, Real rhs) {
              return std::abs(result.x - lhs) < std::abs(result.x - rhs);
            });
        if (nearest != roots.end() &&
            std::abs(result.x - *nearest) <= rootAssignmentTolerance) {
          ++summary.convergedByRoot[std::distance(roots.begin(), nearest)];
          rootClass = std::abs(*nearest - targetRoot) <=
                              rootAssignmentTolerance
                          ? "target"
                          : "competitor";
        } else {
          ++summary.residualOnlySuccesses;
          rootClass = "residual-only";
        }
      } else {
        switch (result.status) {
          case ScalarRootStatus::OutsideDomain:
            ++summary.outsideDomain;
            break;
          case ScalarRootStatus::SecantDenominatorTooSmall:
            ++summary.denominatorFailures;
            break;
          case ScalarRootStatus::MaxIterations:
            ++summary.maxIterations;
            break;
          default:
            ++summary.otherFailures;
            break;
        }
      }
      if (csv != nullptr) {
        REQUIRE_FALSE(caseId.empty());
        *csv << caseId << ',';
        for (std::size_t index = 0; index < roots.size(); ++index) {
          if (index != 0) *csv << '|';
          *csv << std::setprecision(17) << roots[index];
        }
        const bool insideDomain = std::isfinite(result.x) &&
                                  result.x >= domainLower &&
                                  result.x <= domainUpper;
        *csv << ',' << targetRoot << ',' << sampleLower << ',' << sampleUpper
             << ',' << domainLower << ',' << domainUpper << ',' << sampleCount
             << ',' << first << ',' << second << ',' << samples[first] << ','
             << samples[second] << ',' << scalarRootStatusName(result.status)
             << ',' << rootClass << ',' << result.iterations << ',' << result.x
             << ',' << result.fx << ',' << std::abs(result.x - targetRoot)
             << ',' << static_cast<int>(insideDomain) << '\n';
      }
    }
  }
  return summary;
}

struct ResidualScaleSummary {
  int configurations = 0;
  int converged = 0;
  int zeroIteration = 0;
  int parameterAccepted = 0;
  int residualOnlySuccess = 0;
  std::array<int, 6> parameterAcceptedByMultiplicity{};
  int scaleStatusMismatches = 0;
  int scaleIterationMismatches = 0;
  int bitwiseParameterMismatches = 0;
  int parameterClassMismatches = 0;
};

ResidualScaleSummary scanResidualScaleAndMultiplicity(
    bool scaleResidualTolerance, const std::string& policy = "",
    std::ostream* csv = nullptr) {
  constexpr std::array<Real, 5> scales{1, 1e-4, 1e-8, 1e-12, 1e-16};
  constexpr Real root = 0.373;
  constexpr Real outer = root + 0.2;
  constexpr Real inner = root + 0.1;
  constexpr Real baseResidualTolerance = 1e-12;
  constexpr Real parameterTolerance = 1e-8;

  ResidualScaleSummary summary;
  for (int multiplicity = 1; multiplicity <= 6; ++multiplicity) {
    ScalarRootStatus referenceStatus = ScalarRootStatus::MaxIterations;
    int referenceIterations = -1;
    Real referenceParameter = std::numeric_limits<Real>::quiet_NaN();
    bool referenceParameterAccepted = false;
    for (std::size_t scaleIndex = 0; scaleIndex < scales.size(); ++scaleIndex) {
      const Real scale = scales[scaleIndex];
      const auto equation = [=](Real parameter) {
        return scale * std::pow(parameter - root, multiplicity);
      };
      ScalarRootOptions options;
      options.residualTolerance = scaleResidualTolerance
                                      ? scale * baseResidualTolerance
                                      : baseResidualTolerance;
      options.maxIterations = 500;
      options.enforceDomain = true;
      options.lowerBound = 0;
      options.upperBound = 1;
      const auto result = secantResult(equation, outer, inner, options);

      ++summary.configurations;
      summary.converged += result.converged();
      summary.zeroIteration += result.converged() && result.iterations == 0;
      if (result.converged()) {
        if (std::abs(result.x - root) <= parameterTolerance) {
          ++summary.parameterAccepted;
          ++summary.parameterAcceptedByMultiplicity[multiplicity - 1];
        } else {
          ++summary.residualOnlySuccess;
        }
      }

      if (csv != nullptr) {
        REQUIRE_FALSE(policy.empty());
        const bool parameterAccepted =
            result.converged() && std::abs(result.x - root) <= parameterTolerance;
        *csv << std::setprecision(17) << policy << ',' << multiplicity << ','
             << scale << ',' << options.residualTolerance << ','
             << scalarRootStatusName(result.status) << ',' << result.iterations
             << ',' << result.x << ',' << result.fx << ','
             << std::abs(result.x - root) << ','
             << static_cast<int>(result.converged() && result.iterations == 0)
             << ',' << static_cast<int>(parameterAccepted) << '\n';
      }

      if (scaleIndex == 0) {
        referenceStatus = result.status;
        referenceIterations = result.iterations;
        referenceParameter = result.x;
        referenceParameterAccepted =
            result.converged() &&
            std::abs(result.x - root) <= parameterTolerance;
      } else {
        summary.scaleStatusMismatches += result.status != referenceStatus;
        summary.scaleIterationMismatches +=
            result.iterations != referenceIterations;
        summary.bitwiseParameterMismatches += result.x != referenceParameter;
        summary.parameterClassMismatches +=
            (result.converged() &&
             std::abs(result.x - root) <= parameterTolerance) !=
            referenceParameterAccepted;
      }
    }
  }
  return summary;
}

struct ExpandedShiftedPower {
  std::array<Real, 7> coefficients{};
  int degree = 0;
  Real scale = 1;

  [[nodiscard]] Real operator()(Real parameter) const {
    Real value = coefficients[degree];
    for (int index = degree - 1; index >= 0; --index)
      value = value * parameter + coefficients[index];
    return scale * value;
  }

  [[nodiscard]] Real derivative(Real parameter) const {
    if (degree == 0) return 0;
    Real value = degree * coefficients[degree];
    for (int index = degree - 1; index >= 1; --index)
      value = value * parameter + index * coefficients[index];
    return scale * value;
  }
};

ExpandedShiftedPower expandedShiftedPower(Real root, int multiplicity,
                                          Real scale) {
  REQUIRE(multiplicity >= 1);
  REQUIRE(multiplicity <= 6);
  ExpandedShiftedPower result;
  result.coefficients[0] = 1;
  result.scale = scale;
  for (int factor = 0; factor < multiplicity; ++factor) {
    std::array<Real, 7> product{};
    for (int degree = 0; degree <= result.degree; ++degree) {
      product[degree] -= root * result.coefficients[degree];
      product[degree + 1] += result.coefficients[degree];
    }
    result.coefficients = product;
    ++result.degree;
  }
  return result;
}

struct StrictPrecisionSummary {
  int configurations = 0;
  int factorizedSecantConverged = 0;
  int expandedSecantConverged = 0;
  int expandedSecantDenominatorFailures = 0;
  int expandedSecantEqualValueDistinctParameters = 0;
  int expandedNewtonConverged = 0;
  int expandedNewtonBacktrackFailures = 0;
  int expandedNewtonDerivativeFailures = 0;
  int expandedNewtonUnrepresentableFullSteps = 0;
  int expandedRootResidualAboveTolerance = 0;
};

StrictPrecisionSummary scanStrictFinitePrecision() {
  constexpr std::array<Real, 4> scales{1, 1e-4, 1e-8, 1e-12};
  constexpr Real root = 0.373;
  constexpr Real outer = root + 0.2;
  constexpr Real inner = root + 0.1;
  constexpr Real normalizedResidualTolerance = 1e-30;
  StrictPrecisionSummary summary;

  for (int multiplicity = 2; multiplicity <= 6; ++multiplicity) {
    for (const Real scale : scales) {
      const auto factorized = [=](Real parameter) {
        return scale * std::pow(parameter - root, multiplicity);
      };
      const auto expanded = expandedShiftedPower(root, multiplicity, scale);
      ScalarRootOptions options;
      options.residualTolerance = scale * normalizedResidualTolerance;
      options.maxIterations = 500;
      options.maxBacktracks = 200;
      options.enforceDomain = true;
      options.lowerBound = 0;
      options.upperBound = 1;
      options.recordTrace = true;

      const auto factorizedSecant =
          secantResult(factorized, outer, inner, options);
      const auto expandedSecant =
          secantResult([&](Real parameter) { return expanded(parameter); },
                       outer, inner, options);
      const auto expandedNewton = backtrackingNewtonResult(
          [&](Real parameter) { return expanded(parameter); },
          [&](Real parameter) { return expanded.derivative(parameter); }, inner,
          options);

      ++summary.configurations;
      summary.expandedRootResidualAboveTolerance +=
          std::abs(expanded(root)) > options.residualTolerance;
      summary.factorizedSecantConverged += factorizedSecant.converged();
      summary.expandedSecantConverged += expandedSecant.converged();
      summary.expandedSecantDenominatorFailures +=
          expandedSecant.status == ScalarRootStatus::SecantDenominatorTooSmall;
      if (expandedSecant.status ==
          ScalarRootStatus::SecantDenominatorTooSmall) {
        Real previousParameter = outer;
        if (expandedSecant.trace.size() >= 2)
          previousParameter =
              expandedSecant.trace[expandedSecant.trace.size() - 2].x;
        else if (expandedSecant.trace.size() == 1)
          previousParameter = inner;
        summary.expandedSecantEqualValueDistinctParameters +=
            previousParameter != expandedSecant.x &&
            expanded(previousParameter) == expanded(expandedSecant.x);
      }
      summary.expandedNewtonConverged += expandedNewton.converged();
      summary.expandedNewtonBacktrackFailures +=
          expandedNewton.status == ScalarRootStatus::MaxBacktracks;
      summary.expandedNewtonDerivativeFailures +=
          expandedNewton.status == ScalarRootStatus::DerivativeTooSmall;
      if (expandedNewton.status == ScalarRootStatus::MaxBacktracks) {
        const Real derivative = expanded.derivative(expandedNewton.x);
        const Real step = expandedNewton.fx / derivative;
        summary.expandedNewtonUnrepresentableFullSteps +=
            std::isfinite(step) && expandedNewton.x - step == expandedNewton.x;
      }
    }
  }
  return summary;
}
}  // namespace

TEST_CASE("Spline-line contacts have coefficient-proven multiplicity",
          "[RootFinding][MultiplicityGeometry]") {
  const auto line = graphCurve(Polynomial<4, Real>{0, 0, 0, 0});
  const std::vector<std::pair<Polynomial<4, Real>, int>> cases{
      {simpleGap(), 1}, {tangentGap(), 2}, {thirdOrderGap(), 3}};

  for (const auto& [gap, multiplicity] : cases) {
    const auto curve = graphCurve(gap);
    const auto& segment = curve.getPolys().front();
    const auto xPolynomial = getComp(segment, 0);
    const auto yPolynomial = getComp(segment, 1);

    INFO("multiplicity=" << multiplicity);
    REQUIRE(norm(curve(contactParameter) - line(contactParameter)) <= 1e-15);
    REQUIRE(std::abs(xPolynomial(contactParameter) - contactParameter) <=
            1e-15);
    requireCoefficientProvenMultiplicity(yPolynomial, contactParameter,
                                         multiplicity);
  }
}

TEST_CASE("Signed gap and squared distance expose different root orders",
          "[RootFinding][MultiplicityGeometry][ScalarReduction]") {
  // Controlled curve-to-line reductions only: for C(u)=(u,h(u)) and the
  // line L(v)=(v,0), minimizing 0.5*||C(u)-L(v)||^2 over v gives v=u and
  // g(u)=0.5*h(u)^2.  This is not a general curve/curve intersector.
  const std::vector<std::pair<Polynomial<4, Real>, int>> cases{
      {simpleGap(), 1}, {tangentGap(), 2}, {thirdOrderGap(), 3}};

  for (const auto& [signedGap, signedMultiplicity] : cases) {
    const auto curve = graphCurve(signedGap);
    const auto squaredDistance = (signedGap * signedGap) / 2;
    const int squaredMultiplicity = 2 * signedMultiplicity;

    INFO("signed multiplicity=" << signedMultiplicity);
    requireCoefficientProvenMultiplicity(signedGap, contactParameter,
                                         signedMultiplicity);
    requireCoefficientProvenMultiplicity(squaredDistance, contactParameter,
                                         squaredMultiplicity);

    for (const Real parameter : {0.125, contactParameter, 0.75}) {
      const Point closestPointOnLine{parameter, 0};
      const Point difference = curve(parameter) - closestPointOnLine;
      REQUIRE(std::abs(squaredDistance(parameter) -
                       0.5 * dot(difference, difference)) <= 1e-15);
    }
  }
}

TEST_CASE("Secant outcomes distinguish multiplicity and symmetric tangency",
          "[RootFinding][MultiplicityGeometry][Secant]") {
  ScalarRootOptions options;
  options.residualTolerance = 1e-24;
  options.maxIterations = 300;
  options.recordTrace = true;

  const auto simple = secantRootResult(simpleGap(), 0.05, 0.95, options);
  const auto tangent = secantRootResult(tangentGap(), 0.05, 0.95, options);
  const auto thirdOrder =
      secantRootResult(thirdOrderGap(), 0.05, 0.95, options);

  INFO("simple status=" << scalarRootStatusName(simple.status)
                        << ", iterations=" << simple.iterations
                        << ", x=" << simple.x << ", fx=" << simple.fx);
  INFO("tangent status=" << scalarRootStatusName(tangent.status)
                         << ", iterations=" << tangent.iterations
                         << ", x=" << tangent.x << ", fx=" << tangent.fx);
  INFO("third-order status=" << scalarRootStatusName(thirdOrder.status)
                             << ", iterations=" << thirdOrder.iterations
                             << ", x=" << thirdOrder.x
                             << ", fx=" << thirdOrder.fx);
  REQUIRE(simple.converged());
  REQUIRE(tangent.converged());
  REQUIRE(std::abs(simple.x - contactParameter) <= 1e-14);
  REQUIRE(std::abs(tangent.x - contactParameter) <= 1e-8);
  REQUIRE(simple.iterations < tangent.iterations);

  // The cubic is evaluated in double precision.  At this deliberately
  // over-strict residual tolerance, cancellation makes consecutive values
  // equal before the requested residual is reached.
  REQUIRE_FALSE(thirdOrder.converged());
  REQUIRE(thirdOrder.status == ScalarRootStatus::SecantDenominatorTooSmall);
  REQUIRE(std::abs(thirdOrder.fx) > options.residualTolerance);
  REQUIRE(std::abs(thirdOrder.x - contactParameter) <= 2e-6);

  ScalarRootOptions practicalOptions = options;
  practicalOptions.residualTolerance = 1e-12;
  const auto practicalThirdOrder =
      secantRootResult(thirdOrderGap(), 0.05, 0.95, practicalOptions);
  REQUIRE(practicalThirdOrder.converged());
  REQUIRE(std::abs(practicalThirdOrder.x - contactParameter) <= 2e-4);
  REQUIRE(practicalThirdOrder.iterations > 25);

  const Real offset = 0.25;
  const auto symmetricTangency =
      secantRootResult(tangentGap(), contactParameter - offset,
                       contactParameter + offset, options);
  REQUIRE_FALSE(symmetricTangency.converged());
  REQUIRE(symmetricTangency.status ==
          ScalarRootStatus::SecantDenominatorTooSmall);
  REQUIRE(symmetricTangency.iterations == 0);

  const auto transverseDistance = (simpleGap() * simpleGap()) / 2;
  const auto tangentDistance = (tangentGap() * tangentGap()) / 2;
  const auto transverseDistanceResult =
      secantRootResult(transverseDistance, 0.05, 0.95, practicalOptions);
  const auto tangentDistanceResult =
      secantRootResult(tangentDistance, 0.05, 0.95, practicalOptions);
  INFO("transverse squared-distance iterations="
       << transverseDistanceResult.iterations << ", parameter error="
       << std::abs(transverseDistanceResult.x - contactParameter));
  INFO("tangent squared-distance iterations="
       << tangentDistanceResult.iterations << ", parameter error="
       << std::abs(tangentDistanceResult.x - contactParameter));
  REQUIRE(transverseDistanceResult.converged());
  REQUIRE(tangentDistanceResult.converged());
  REQUIRE(transverseDistanceResult.iterations > simple.iterations);
  REQUIRE(std::abs(tangentDistanceResult.x - contactParameter) >
          std::abs(transverseDistanceResult.x - contactParameter));
}

TEST_CASE("Nearest-point branch switching requires a local branch interval",
          "[RootFinding][ScalarReduction][BranchSwitch]") {
  // This models two already-detected candidate segments whose nearest points
  // to (u,0) are (-a,0) and (a,0).  The minimum of the two squared-distance
  // branches is continuous but is not differentiable where the active branch
  // switches.  It is an interface test for scalar reduction, not a general
  // curve/curve candidate detector.
  constexpr Real branchOffset = 0.5;
  const auto leftBranch = [=](Real u) {
    const Real distance = u + branchOffset;
    return 0.5 * distance * distance;
  };
  const auto rightBranch = [=](Real u) {
    const Real distance = u - branchOffset;
    return 0.5 * distance * distance;
  };
  const auto reducedDistance = [&](Real u) {
    return std::min(leftBranch(u), rightBranch(u));
  };

  constexpr Real finiteDifferenceStep = 1e-6;
  const Real switchValue = reducedDistance(0);
  const Real leftSlope =
      (switchValue - reducedDistance(-finiteDifferenceStep)) /
      finiteDifferenceStep;
  const Real rightSlope =
      (reducedDistance(finiteDifferenceStep) - switchValue) /
      finiteDifferenceStep;
  REQUIRE(std::abs(reducedDistance(-finiteDifferenceStep) -
                   reducedDistance(finiteDifferenceStep)) <= 1e-15);
  REQUIRE(leftSlope > 0.49);
  REQUIRE(rightSlope < -0.49);

  ScalarRootOptions options;
  options.residualTolerance = 1e-14;
  options.maxIterations = 100;
  options.enforceDomain = true;
  options.lowerBound = -1;
  options.upperBound = 1;

  const auto crossBranch = secantResult(reducedDistance, -0.9, 0.9, options);
  REQUIRE_FALSE(crossBranch.converged());
  REQUIRE(crossBranch.status == ScalarRootStatus::SecantDenominatorTooSmall);
  REQUIRE(crossBranch.iterations == 0);

  ScalarRootOptions leftOptions = options;
  leftOptions.upperBound = 0;
  const auto leftRoot = secantResult(reducedDistance, -0.9, -0.7, leftOptions);
  INFO("left branch status=" << scalarRootStatusName(leftRoot.status)
                             << ", iterations=" << leftRoot.iterations
                             << ", x=" << leftRoot.x << ", fx=" << leftRoot.fx);
  REQUIRE(leftRoot.converged());
  REQUIRE(std::abs(leftRoot.x + branchOffset) <= 2e-7);

  ScalarRootOptions rightOptions = options;
  rightOptions.lowerBound = 0;
  const auto rightRoot = secantResult(reducedDistance, 0.7, 0.9, rightOptions);
  INFO("right branch status=" << scalarRootStatusName(rightRoot.status)
                              << ", iterations=" << rightRoot.iterations
                              << ", x=" << rightRoot.x
                              << ", fx=" << rightRoot.fx);
  REQUIRE(rightRoot.converged());
  REQUIRE(std::abs(rightRoot.x - branchOffset) <= 2e-7);
}

TEST_CASE("Endpoint multiple roots remain inside the local parameter domain",
          "[RootFinding][MultiplicityGeometry][Endpoint]") {
  const Polynomial<4, Real> endpointDouble{0, 0, 1, 0};
  const Polynomial<4, Real> endpointTriple{0, 0, 0, 1};
  requireCoefficientProvenMultiplicity(endpointDouble, 0, 2);
  requireCoefficientProvenMultiplicity(endpointTriple, 0, 3);

  ScalarRootOptions options;
  options.residualTolerance = 1e-12;
  options.maxIterations = 200;
  options.enforceDomain = true;
  options.lowerBound = 0;
  options.upperBound = 1;

  const auto doubleRoot = secantRootResult(endpointDouble, 1, 0.8, options);
  const auto tripleRoot = secantRootResult(endpointTriple, 1, 0.8, options);
  REQUIRE(doubleRoot.converged());
  REQUIRE(tripleRoot.converged());
  REQUIRE(doubleRoot.x >= options.lowerBound);
  REQUIRE(tripleRoot.x >= options.lowerBound);
  REQUIRE(std::abs(doubleRoot.x) <= 2e-6);
  REQUIRE(std::abs(tripleRoot.x) <= 2e-4);
}

TEST_CASE("Absolute residual stopping depends on scalar function scale",
          "[RootFinding][MultiplicityGeometry][FinitePrecision]") {
  constexpr Real smallScale = 1e-14;
  const auto unscaled = simpleGap();
  const auto scaled = unscaled * smallScale;

  ScalarRootOptions absoluteOptions;
  absoluteOptions.residualTolerance = 1e-12;
  absoluteOptions.maxIterations = 100;
  const auto unscaledResult =
      secantRootResult(unscaled, 0.05, 0.95, absoluteOptions);
  const auto scaledResult =
      secantRootResult(scaled, 0.05, 0.95, absoluteOptions);

  REQUIRE(unscaledResult.converged());
  REQUIRE(std::abs(unscaledResult.x - contactParameter) <= 1e-14);
  REQUIRE(scaledResult.converged());
  REQUIRE(scaledResult.iterations == 0);
  REQUIRE(std::abs(scaledResult.x - contactParameter) > 0.5);

  ScalarRootOptions scaleAwareOptions = absoluteOptions;
  scaleAwareOptions.residualTolerance = 1e-26;
  const auto scaleAwareResult =
      secantRootResult(scaled, 0.05, 0.95, scaleAwareOptions);
  REQUIRE(scaleAwareResult.converged());
  REQUIRE(std::abs(scaleAwareResult.x - contactParameter) <= 1e-14);
}

TEST_CASE(
    "Residual scaling does not certify parameter accuracy at high "
    "multiplicity",
    "[RootFinding][MultiplicityGeometry][FinitePrecision]"
    "[StoppingPressure]") {
  const auto absolute = scanResidualScaleAndMultiplicity(false);
  const auto normalized = scanResidualScaleAndMultiplicity(true);
  INFO("absolute: configurations="
       << absolute.configurations << ", converged=" << absolute.converged
       << ", zero-iteration=" << absolute.zeroIteration
       << ", parameter-accepted=" << absolute.parameterAccepted
       << ", residual-only=" << absolute.residualOnlySuccess
       << ", status-mismatches=" << absolute.scaleStatusMismatches
       << ", iteration-mismatches=" << absolute.scaleIterationMismatches
       << ", bitwise-parameter-mismatches="
       << absolute.bitwiseParameterMismatches
       << ", parameter-class-mismatches=" << absolute.parameterClassMismatches);
  INFO("normalized: configurations="
       << normalized.configurations << ", converged=" << normalized.converged
       << ", zero-iteration=" << normalized.zeroIteration
       << ", parameter-accepted=" << normalized.parameterAccepted
       << ", residual-only=" << normalized.residualOnlySuccess
       << ", status-mismatches=" << normalized.scaleStatusMismatches
       << ", iteration-mismatches=" << normalized.scaleIterationMismatches
       << ", bitwise-parameter-mismatches="
       << normalized.bitwiseParameterMismatches
       << ", parameter-class-mismatches="
       << normalized.parameterClassMismatches);

  REQUIRE(absolute.configurations == 30);
  REQUIRE(normalized.configurations == 30);
  REQUIRE(absolute.converged == 30);
  REQUIRE(normalized.converged == 30);
  REQUIRE(absolute.zeroIteration == 15);
  REQUIRE(absolute.parameterAccepted == 3);
  REQUIRE(absolute.parameterAcceptedByMultiplicity ==
          std::array<int, 6>{3, 0, 0, 0, 0, 0});
  REQUIRE(absolute.residualOnlySuccess == 27);
  REQUIRE(absolute.scaleStatusMismatches == 0);
  REQUIRE(absolute.scaleIterationMismatches == 22);
  REQUIRE(absolute.bitwiseParameterMismatches == 22);
  REQUIRE(absolute.parameterClassMismatches == 2);
  REQUIRE(normalized.zeroIteration == 0);
  REQUIRE(normalized.scaleStatusMismatches == 0);
  REQUIRE(normalized.scaleIterationMismatches == 0);
  REQUIRE(normalized.bitwiseParameterMismatches == 1);
  REQUIRE(normalized.parameterClassMismatches == 0);
  REQUIRE(normalized.parameterAccepted == 5);
  REQUIRE(normalized.parameterAcceptedByMultiplicity ==
          std::array<int, 6>{5, 0, 0, 0, 0, 0});
  REQUIRE(normalized.residualOnlySuccess == 25);
  REQUIRE(normalized.parameterAccepted + normalized.residualOnlySuccess ==
          normalized.converged);
}

TEST_CASE("Expanded powers expose finite-precision stopping floors",
          "[RootFinding][MultiplicityGeometry][FinitePrecision]"
          "[StoppingPressure]") {
  const auto summary = scanStrictFinitePrecision();
  INFO("configurations="
       << summary.configurations
       << ", factorized-secant-converged=" << summary.factorizedSecantConverged
       << ", expanded-secant-converged=" << summary.expandedSecantConverged
       << ", expanded-secant-denominator-failures="
       << summary.expandedSecantDenominatorFailures
       << ", expanded-secant-equal-value-distinct-parameters="
       << summary.expandedSecantEqualValueDistinctParameters
       << ", expanded-newton-converged=" << summary.expandedNewtonConverged
       << ", expanded-newton-backtrack-failures="
       << summary.expandedNewtonBacktrackFailures
       << ", expanded-newton-derivative-failures="
       << summary.expandedNewtonDerivativeFailures
       << ", expanded-newton-unrepresentable-full-steps="
       << summary.expandedNewtonUnrepresentableFullSteps
       << ", expanded-root-residual-above-tolerance="
       << summary.expandedRootResidualAboveTolerance);

  REQUIRE(summary.configurations == 20);
  REQUIRE(summary.factorizedSecantConverged == 20);
  REQUIRE(summary.expandedSecantConverged == 11);
  REQUIRE(summary.expandedSecantDenominatorFailures == 9);
  REQUIRE(summary.expandedSecantEqualValueDistinctParameters == 9);
  REQUIRE(summary.expandedNewtonConverged == 16);
  REQUIRE(summary.expandedNewtonBacktrackFailures == 4);
  REQUIRE(summary.expandedNewtonDerivativeFailures == 0);
  REQUIRE(summary.expandedNewtonUnrepresentableFullSteps == 0);
  REQUIRE(summary.expandedRootResidualAboveTolerance == 12);
  REQUIRE(summary.expandedSecantConverged +
              summary.expandedSecantDenominatorFailures ==
          summary.configurations);
  REQUIRE(summary.expandedNewtonConverged +
              summary.expandedNewtonBacktrackFailures +
              summary.expandedNewtonDerivativeFailures ==
          summary.configurations);
}

TEST_CASE("An unrepresentable root exposes rounded-step stagnation",
          "[RootFinding][MultiplicityGeometry][FinitePrecision]"
          "[StoppingPressure][ULP]") {
  constexpr Real representableParameter = 0.5;
  const Real predecessor = std::nextafter(representableParameter, Real{0});
  const Real downwardUlp = representableParameter - predecessor;
  const Real rootOffset = downwardUlp / 4;
  const auto equation = [=](Real parameter) {
    return parameter - representableParameter + rootOffset;
  };
  const auto derivative = [](Real) { return Real{1}; };
  REQUIRE(rootOffset > 0);
  REQUIRE(representableParameter - rootOffset == representableParameter);

  ScalarRootOptions options;
  options.residualTolerance = rootOffset / 2;
  options.maxIterations = 10;
  options.maxBacktracks = 10;
  options.enforceDomain = true;
  options.lowerBound = 0;
  options.upperBound = 1;
  options.recordTrace = true;

  const auto secant =
      secantResult(equation, predecessor, representableParameter, options);
  REQUIRE_FALSE(secant.converged());
  REQUIRE(secant.status == ScalarRootStatus::SecantDenominatorTooSmall);
  REQUIRE(secant.iterations == 1);
  REQUIRE(secant.trace.size() == 1);
  REQUIRE(secant.trace.front().step == rootOffset);
  REQUIRE(secant.trace.front().x == representableParameter);
  REQUIRE(std::abs(secant.fx) > options.residualTolerance);

  const auto newton = backtrackingNewtonResult(equation, derivative,
                                               representableParameter, options);
  REQUIRE_FALSE(newton.converged());
  REQUIRE(newton.status == ScalarRootStatus::MaxBacktracks);
  REQUIRE(newton.iterations == 0);
  REQUIRE(newton.trace.empty());
  REQUIRE(std::abs(newton.fx) > options.residualTolerance);
}

TEST_CASE("Coincident spline and line produce a non-isolated zero set",
          "[RootFinding][MultiplicityGeometry][NonIsolated]") {
  const Polynomial<4, Real> zeroGap{0, 0, 0, 0};
  const auto first = graphCurve(zeroGap);
  const auto coincident = graphCurve(zeroGap);

  for (const Real parameter : {0.0, 0.25, 0.5, 0.75, 1.0})
    REQUIRE(norm(first(parameter) - coincident(parameter)) == 0);

  ScalarRootOptions options;
  options.residualTolerance = 1e-14;
  const auto arbitraryRoot = secantRootResult(zeroGap, 0, 1, options);
  REQUIRE(arbitraryRoot.converged());
  REQUIRE(arbitraryRoot.x == 1);
  REQUIRE(arbitraryRoot.iterations == 0);
  REQUIRE(zeroGap(0.25) == 0);
  REQUIRE(zeroGap(0.75) == 0);
}

TEST_CASE("Piecewise spline nearest-point reduction exposes a branch switch",
          "[RootFinding][ScalarReduction][PiecewiseBranchSwitch]") {
  // Candidate generation is deliberately out of scope: this test starts with
  // an actual piecewise Curve whose three candidate pieces are already known.
  // The closest-point calculation below is test-only and exact for its linear
  // pieces; it is not a general curve/curve intersector.
  const auto target = branchSwitchTarget();
  REQUIRE(norm(target(1) - Point{-0.5, 1}) <= 1e-15);
  REQUIRE(norm(target(2) - Point{0.5, 1}) <= 1e-15);

  const auto queryPoint = [](Real parameter) {
    return Point{-1 + 2 * parameter, 0};
  };
  const auto reducedDistance = [&](Real parameter) {
    return closestPointOnLinearPieces(target, queryPoint(parameter))
        .halfSquaredDistance;
  };

  constexpr Real switchParameter = 0.5;
  constexpr Real finiteDifferenceStep = 1e-6;
  const auto leftOfSwitch = closestPointOnLinearPieces(
      target, queryPoint(switchParameter - finiteDifferenceStep));
  const auto rightOfSwitch = closestPointOnLinearPieces(
      target, queryPoint(switchParameter + finiteDifferenceStep));
  REQUIRE(leftOfSwitch.piece == 0);
  REQUIRE(rightOfSwitch.piece == 2);
  REQUIRE(std::abs(leftOfSwitch.halfSquaredDistance -
                   rightOfSwitch.halfSquaredDistance) <= 1e-15);

  const Real switchValue = reducedDistance(switchParameter);
  const Real leftSlope =
      (switchValue - reducedDistance(switchParameter - finiteDifferenceStep)) /
      finiteDifferenceStep;
  const Real rightSlope =
      (reducedDistance(switchParameter + finiteDifferenceStep) - switchValue) /
      finiteDifferenceStep;
  REQUIRE(leftSlope > 0.99);
  REQUIRE(rightSlope < -0.99);

  ScalarRootOptions options;
  options.residualTolerance = 1e-14;
  options.maxIterations = 100;
  options.enforceDomain = true;
  options.lowerBound = 0;
  options.upperBound = 1;

  const auto crossBranch = secantResult(reducedDistance, 0.1, 0.9, options);
  REQUIRE_FALSE(crossBranch.converged());
  REQUIRE(crossBranch.status == ScalarRootStatus::SecantDenominatorTooSmall);
  REQUIRE(crossBranch.iterations == 0);

  ScalarRootOptions leftOptions = options;
  leftOptions.upperBound = switchParameter;
  const auto leftRoot = secantResult(reducedDistance, 0.05, 0.15, leftOptions);
  REQUIRE(leftRoot.converged());
  REQUIRE(std::abs(leftRoot.x - 0.25) <= 2e-7);

  ScalarRootOptions rightOptions = options;
  rightOptions.lowerBound = switchParameter;
  const auto rightRoot =
      secantResult(reducedDistance, 0.85, 0.95, rightOptions);
  REQUIRE(rightRoot.converged());
  REQUIRE(std::abs(rightRoot.x - 0.75) <= 2e-7);
}

TEST_CASE("Local overlap and near coincidence need geometric classification",
          "[RootFinding][MultiplicityGeometry][Degeneracy]") {
  const auto baseline = twoPieceGraph(0, 0);
  const auto locallyOverlapping = twoPieceGraph(0, 1e-4);
  REQUIRE_FALSE(baseline.equal(locallyOverlapping, 1e-10));

  const auto firstPieceGap = getComp(locallyOverlapping.getPolys()[0], 1) -
                             getComp(baseline.getPolys()[0], 1);
  const auto secondPieceGap = getComp(locallyOverlapping.getPolys()[1], 1) -
                              getComp(baseline.getPolys()[1], 1);
  REQUIRE(firstPieceGap(0.25) == 0);
  REQUIRE(firstPieceGap(0.75) == 0);
  REQUIRE(secondPieceGap(0) == 0);
  REQUIRE(secondPieceGap(0.5) > 0);

  ScalarRootOptions options;
  options.residualTolerance = 1e-12;
  const auto localOverlapResult =
      secantRootResult(firstPieceGap, 0.2, 0.8, options);
  REQUIRE(localOverlapResult.converged());
  REQUIRE(localOverlapResult.iterations == 0);
  REQUIRE(firstPieceGap(0.4) == 0);
  REQUIRE(firstPieceGap(0.6) == 0);

  constexpr Real nearOffset = 1e-14;
  const Polynomial<4, Real> nearCoincidentGap{nearOffset, 0, 0, 0};
  const auto toleranceLevelResult =
      secantRootResult(nearCoincidentGap, 0.2, 0.8, options);
  REQUIRE(toleranceLevelResult.converged());
  REQUIRE(toleranceLevelResult.iterations == 0);

  ScalarRootOptions strictOptions = options;
  strictOptions.residualTolerance = 1e-16;
  const auto strictResult =
      secantRootResult(nearCoincidentGap, 0.2, 0.8, strictOptions);
  REQUIRE_FALSE(strictResult.converged());
  REQUIRE(strictResult.status == ScalarRootStatus::SecantDenominatorTooSmall);
}

TEST_CASE("Test-side combined acceptance rejects residual-only false success",
          "[RootFinding][MultiplicityGeometry][StoppingCriterion]") {
  // This is a postcondition prototype for future geometry code.  It combines
  // scalar convergence with parameter localization, a geometry-space check,
  // and prior isolation classification without changing the production root
  // solver or its default strategy.
  ScalarRootOptions options;
  options.residualTolerance = 1e-12;
  options.maxIterations = 100;
  options.recordTrace = true;

  const auto valid = secantRootResult(simpleGap(), 0.05, 0.95, options);
  const GeometryRootAcceptance validEvidence{
      1e-13, 1e-12, std::abs(simpleGap()(valid.x)), 1e-12, true};
  REQUIRE(geometryAwareAccepts(valid, validEvidence));

  const auto scaled = simpleGap() * 1e-14;
  const auto residualOnly = secantRootResult(scaled, 0.05, 0.95, options);
  REQUIRE(residualOnly.converged());
  REQUIRE(residualOnly.iterations == 0);
  const GeometryRootAcceptance residualOnlyEvidence{
      0.9, 1e-12, std::abs(simpleGap()(residualOnly.x)), 1e-12, true};
  REQUIRE_FALSE(geometryAwareAccepts(residualOnly, residualOnlyEvidence));

  const Polynomial<4, Real> zeroGap{0, 0, 0, 0};
  const auto nonIsolated = secantRootResult(zeroGap, 0.2, 0.8, options);
  const GeometryRootAcceptance nonIsolatedEvidence{1e-13, 1e-12, 0, 1e-12,
                                                   false};
  REQUIRE_FALSE(geometryAwareAccepts(nonIsolated, nonIsolatedEvidence));

  const auto multipleRoot = secantRootResult(tangentGap(), 0.05, 0.95, options);
  REQUIRE(multipleRoot.converged());
  const GeometryRootAcceptance weakParameterEvidence{
      0.9, 1e-8, std::abs(tangentGap()(multipleRoot.x)), 1e-12, true};
  REQUIRE_FALSE(geometryAwareAccepts(multipleRoot, weakParameterEvidence));
}

TEST_CASE("Paper-guided same-side ratios keep multiple-root iterates in domain",
          "[RootFinding][MultiplicityGeometry][InitialRatio][Domain]") {
  // The paper writes k0=(x1-alpha)/(x0-alpha).  Choosing 0<k0<1 and
  // sufficiently small root-relative errors is a local sufficient condition
  // for convergence at any finite multiple root.  Here the exact monomial
  // model lets us test the parameter-domain consequence without claiming that
  // alpha or its multiplicity is already known by production geometry code.
  struct Case {
    Real root;
    Real outerError;
    int multiplicity;
  };
  const std::vector<Case> cases{
      {0, 0.2, 2}, {0, 0.2, 3}, {0.5, 0.1, 2}, {0.5, -0.1, 3}, {1, -0.2, 4}};

  for (const auto& testCase : cases) {
    constexpr Real initialRatio = 0.5;
    const Real x0 = testCase.root + testCase.outerError;
    const Real x1 = testCase.root + initialRatio * testCase.outerError;
    INFO("root=" << testCase.root << ", multiplicity=" << testCase.multiplicity
                 << ", x0=" << x0 << ", x1=" << x1);
    REQUIRE((x1 - testCase.root) / (x0 - testCase.root) ==
            Catch::Approx(initialRatio));

    ScalarRootOptions options;
    options.residualTolerance = 1e-18;
    options.maxIterations = 300;
    options.enforceDomain = true;
    options.lowerBound = 0;
    options.upperBound = 1;
    options.recordTrace = true;
    const auto result = secantResult(
        shiftedMonomial(testCase.root, testCase.multiplicity), x0, x1, options);
    INFO("status=" << scalarRootStatusName(result.status)
                   << ", iterations=" << result.iterations << ", x=" << result.x
                   << ", fx=" << result.fx);
    REQUIRE(result.converged());
    REQUIRE(result.status != ScalarRootStatus::OutsideDomain);
    REQUIRE(result.x >= options.lowerBound);
    REQUIRE(result.x <= options.upperBound);
    for (const auto& iteration : result.trace) {
      REQUIRE(iteration.x >= options.lowerBound);
      REQUIRE(iteration.x <= options.upperBound);
    }
  }
}

TEST_CASE(
    "Even monomial nonconvergence is confined to model ratio exceptions",
    "[RootFinding][MultiplicityGeometry][InitialRatio][FailureBoundary]") {
  // For f=(x-alpha)^(2m), the paper gives an if-and-only-if model
  // characterization after iterating h(k).  This test implements that ratio
  // analysis for the double root.  The characterization must not be promoted
  // to a necessary condition for a general perturbed smooth function.
  constexpr Real root = 0.5;
  constexpr Real initialError = 0.01;
  const Real negativeFixedPoint = -(1 + std::sqrt(5.0)) / 2;
  const std::vector<Real> genericRatios{0.5, -0.5, -1.4, -1.7, -2.5};

  ScalarRootOptions options;
  options.residualTolerance = 1e-18;
  options.maxIterations = 300;
  options.enforceDomain = true;
  options.lowerBound = 0;
  options.upperBound = 1;

  for (const Real ratio : genericRatios) {
    const auto assessment = assessEvenMonomialRatio(2, ratio);
    INFO("ratio=" << ratio << ", terminal=" << assessment.terminalRatio
                  << ", model iterations=" << assessment.modelIterations);
    REQUIRE(assessment.reachesGenericConvergenceRegion);
    REQUIRE_FALSE(assessment.hitsExceptionalRatio);
    const auto result =
        secantResult(shiftedMonomial(root, 2), root + initialError,
                     root + ratio * initialError, options);
    REQUIRE(result.converged());
    REQUIRE(result.status != ScalarRootStatus::OutsideDomain);
  }

  const auto divergentAssessment =
      assessEvenMonomialRatio(2, negativeFixedPoint);
  REQUIRE(divergentAssessment.hitsExceptionalRatio);
  const auto divergent =
      secantResult(shiftedMonomial(root, 2), root + initialError,
                   root + negativeFixedPoint * initialError, options);
  REQUIRE_FALSE(divergent.converged());
  REQUIRE(divergent.status == ScalarRootStatus::OutsideDomain);

  const auto symmetricAssessment = assessEvenMonomialRatio(2, -1);
  REQUIRE(symmetricAssessment.hitsExceptionalRatio);
  const auto symmetric =
      secantResult(shiftedMonomial(root, 2), root + initialError,
                   root - initialError, options);
  REQUIRE_FALSE(symmetric.converged());
  REQUIRE(symmetric.status == ScalarRootStatus::SecantDenominatorTooSmall);

  const auto mapsToSymmetryAssessment = assessEvenMonomialRatio(2, -2);
  REQUIRE(mapsToSymmetryAssessment.hitsExceptionalRatio);
  const auto mapsToSymmetry =
      secantResult(shiftedMonomial(root, 2), root + initialError,
                   root - 2 * initialError, options);
  REQUIRE_FALSE(mapsToSymmetry.converged());
  REQUIRE(mapsToSymmetry.status == ScalarRootStatus::SecantDenominatorTooSmall);
}

TEST_CASE("Odd multiple roots distinguish theorem exclusions from failures",
          "[RootFinding][MultiplicityGeometry][InitialRatio][OddRoot]") {
  // For odd multiplicity, every fixed k0 outside {-1,0,1} is covered by the
  // paper's local sufficient condition.  The excluded value k0=-1 reaches
  // the root in one secant step for the exact odd monomial; it is excluded by
  // the paper's non-termination hypothesis, not classified as divergence.
  constexpr Real root = 0.5;
  constexpr Real initialError = 0.01;
  ScalarRootOptions options;
  options.residualTolerance = 1e-18;
  options.maxIterations = 300;
  options.enforceDomain = true;
  options.lowerBound = 0;
  options.upperBound = 1;

  for (const Real ratio : {-3.0, -1.7, -0.5, 0.5, 2.0}) {
    const auto result =
        secantResult(shiftedMonomial(root, 3), root + initialError,
                     root + ratio * initialError, options);
    INFO("ratio=" << ratio << ", status=" << scalarRootStatusName(result.status)
                  << ", iterations=" << result.iterations);
    REQUIRE(result.converged());
    REQUIRE(result.status != ScalarRootStatus::OutsideDomain);
  }

  const auto finiteTermination =
      secantResult(shiftedMonomial(root, 3), root + initialError,
                   root - initialError, options);
  REQUIRE(finiteTermination.converged());
  REQUIRE(finiteTermination.iterations == 1);
  REQUIRE(finiteTermination.x == Catch::Approx(root));
}

TEST_CASE("Recorded endpoint overshoot is not a multiple-root ratio failure",
          "[RootFinding][InitialRatio][RecordedOvershoot]") {
  // This is the only strict-domain failure of the endpoint-secant strategy in
  // the 120192-call audit corpus.  Its root is simple, so the multiple-root
  // exceptional-ratio characterization does not explain the failure.  The
  // full segment endpoints are not a certified near-root pair.  Later tests
  // also show that they bracket the root, but raw secant does not preserve
  // that bracket.  A test-only pair localized on one side stays in-domain.
  const Polynomial<4, Real> polynomial{
      -1.44800046752990851928e-06, 0.0155187050594431663608,
      -14.0574862296960070296, 276.565767559580990564};
  constexpr Real lowerBound = 0;
  constexpr Real upperBound = 0.000561269596850459120616;
  constexpr Real referenceRoot = 0.000102873946068592325145;
  REQUIRE(std::abs(polynomial(referenceRoot)) <= 1e-20);
  REQUIRE(std::abs(derivativeAt(polynomial, 1, referenceRoot)) >= 1e-3L);

  ScalarRootOptions options;
  options.residualTolerance = 2e-16;
  options.maxIterations = 200;
  options.enforceDomain = true;
  options.lowerBound = lowerBound;
  options.upperBound = upperBound;
  options.recordTrace = true;

  const auto endpoints =
      secantRootResult(polynomial, lowerBound, upperBound, options);
  REQUIRE_FALSE(endpoints.converged());
  REQUIRE(endpoints.status == ScalarRootStatus::OutsideDomain);
  const Real endpointRatio =
      (upperBound - referenceRoot) / (lowerBound - referenceRoot);
  REQUIRE(endpointRatio < -4);

  const Real outerError = 0.1 * (upperBound - referenceRoot);
  constexpr Real localRatio = 0.5;
  const Real localX0 = referenceRoot + outerError;
  const Real localX1 = referenceRoot + localRatio * outerError;
  REQUIRE((localX1 - referenceRoot) / (localX0 - referenceRoot) ==
          Catch::Approx(localRatio));
  const auto localized =
      secantRootResult(polynomial, localX0, localX1, options);
  INFO("localized status=" << scalarRootStatusName(localized.status)
                           << ", iterations=" << localized.iterations
                           << ", x=" << localized.x << ", fx=" << localized.fx);
  REQUIRE(localized.converged());
  REQUIRE(localized.status != ScalarRootStatus::OutsideDomain);
  REQUIRE(std::abs(localized.x - referenceRoot) <= 1e-14);
  for (const auto& iteration : localized.trace) {
    REQUIRE(iteration.x >= lowerBound);
    REQUIRE(iteration.x <= upperBound);
  }
}

TEST_CASE("Several candidate roots create distinct secant attraction basins",
          "[RootFinding][AttractionBasin][WrongRoot]") {
  // These are controlled cubic coordinate equations compatible with a local
  // cubic spline segment, not recorded production geometry calls.  The middle
  // root 0.5 is the intended target in the first scan; the double root 0.25 is
  // the intended target in the second scan.
  const Polynomial<4, Real> threeSimpleRoots{-0.09375, 0.6875, -1.5, 1};
  const std::vector<Real> simpleRoots{0.25, 0.5, 0.75};
  for (const Real root : simpleRoots)
    REQUIRE(std::abs(threeSimpleRoots(root)) <= 1e-15);

  const auto simpleScan =
      scanSecantBasins(threeSimpleRoots, simpleRoots, 0, 1, 0, 1);
  INFO("three-simple-root basins=" << simpleScan.convergedByRoot[0] << ","
                                   << simpleScan.convergedByRoot[1] << ","
                                   << simpleScan.convergedByRoot[2]
                                   << ", outside=" << simpleScan.outsideDomain);
  REQUIRE(simpleScan.total() == 380);
  REQUIRE((simpleScan.convergedByRoot == std::vector<int>{96, 134, 96}));
  REQUIRE(simpleScan.outsideDomain == 54);
  REQUIRE(simpleScan.residualOnlySuccesses == 0);
  REQUIRE(simpleScan.denominatorFailures == 0);
  REQUIRE(simpleScan.maxIterations == 0);
  REQUIRE(simpleScan.otherFailures == 0);

  ScalarRootOptions options;
  options.residualTolerance = 1e-14;
  options.maxIterations = 200;
  options.enforceDomain = true;
  options.lowerBound = 0;
  options.upperBound = 1;
  const auto wrongLeft =
      secantRootResult(threeSimpleRoots, 0.025, 0.075, options);
  const auto wrongRight =
      secantRootResult(threeSimpleRoots, 0.025, 0.675, options);
  REQUIRE(wrongLeft.converged());
  REQUIRE(wrongRight.converged());
  REQUIRE(std::abs(wrongLeft.x - 0.25) <= 1e-12);
  REQUIRE(std::abs(wrongRight.x - 0.75) <= 1e-12);
  REQUIRE(std::abs(wrongLeft.x - 0.5) >= 0.2);
  REQUIRE(std::abs(wrongRight.x - 0.5) >= 0.2);

  const Polynomial<4, Real> doubleAndSimpleRoot{-0.046875, 0.4375, -1.25, 1};
  const std::vector<Real> mixedRoots{0.25, 0.75};
  REQUIRE(std::abs(doubleAndSimpleRoot(0.25)) <= 1e-15);
  REQUIRE(std::abs(derivativeAt(doubleAndSimpleRoot, 1, 0.25)) <= 1e-15);
  REQUIRE(std::abs(derivativeAt(doubleAndSimpleRoot, 2, 0.25)) >= 0.5);
  REQUIRE(std::abs(doubleAndSimpleRoot(0.75)) <= 1e-15);
  REQUIRE(std::abs(derivativeAt(doubleAndSimpleRoot, 1, 0.75)) >= 0.1);

  const auto mixedScan =
      scanSecantBasins(doubleAndSimpleRoot, mixedRoots, 0, 1, 0, 1);
  INFO("double/simple basins=" << mixedScan.convergedByRoot[0] << ","
                               << mixedScan.convergedByRoot[1]
                               << ", outside=" << mixedScan.outsideDomain);
  REQUIRE(mixedScan.total() == 380);
  REQUIRE((mixedScan.convergedByRoot == std::vector<int>{194, 94}));
  REQUIRE(mixedScan.outsideDomain == 92);
  REQUIRE(mixedScan.residualOnlySuccesses == 0);
  REQUIRE(mixedScan.denominatorFailures == 0);
  REQUIRE(mixedScan.maxIterations == 0);
  REQUIRE(mixedScan.otherFailures == 0);

  const auto wrongSimpleRoot =
      secantRootResult(doubleAndSimpleRoot, 0.025, 0.475, options);
  REQUIRE(wrongSimpleRoot.converged());
  REQUIRE(std::abs(wrongSimpleRoot.x - 0.75) <= 1e-12);
  REQUIRE(std::abs(wrongSimpleRoot.x - 0.25) >= 0.4);
}

TEST_CASE("Candidate domains reject competing secant attraction basins",
          "[RootFinding][AttractionBasin][CandidateDomain]") {
  const Polynomial<4, Real> threeSimpleRoots{-0.09375, 0.6875, -1.5, 1};
  const std::vector<Real> simpleRoots{0.25, 0.5, 0.75};
  const auto localizedSimple =
      scanSecantBasins(threeSimpleRoots, simpleRoots, 0.35, 0.65, 0.35, 0.65);
  INFO("localized simple basins=" << localizedSimple.convergedByRoot[0] << ","
                                  << localizedSimple.convergedByRoot[1] << ","
                                  << localizedSimple.convergedByRoot[2]
                                  << ", outside="
                                  << localizedSimple.outsideDomain);
  REQUIRE(localizedSimple.total() == 380);
  REQUIRE((localizedSimple.convergedByRoot == std::vector<int>{0, 364, 0}));
  REQUIRE(localizedSimple.outsideDomain == 16);
  REQUIRE(localizedSimple.residualOnlySuccesses == 0);
  REQUIRE(localizedSimple.denominatorFailures == 0);
  REQUIRE(localizedSimple.maxIterations == 0);
  REQUIRE(localizedSimple.otherFailures == 0);

  const Polynomial<4, Real> doubleAndSimpleRoot{-0.046875, 0.4375, -1.25, 1};
  const std::vector<Real> mixedRoots{0.25, 0.75};
  const auto localizedDouble =
      scanSecantBasins(doubleAndSimpleRoot, mixedRoots, 0.05, 0.45, 0.05, 0.45);
  INFO("localized double basins=" << localizedDouble.convergedByRoot[0] << ","
                                  << localizedDouble.convergedByRoot[1]
                                  << ", outside="
                                  << localizedDouble.outsideDomain);
  REQUIRE(localizedDouble.total() == 380);
  REQUIRE((localizedDouble.convergedByRoot == std::vector<int>{279, 0}));
  REQUIRE(localizedDouble.outsideDomain == 101);
  REQUIRE(localizedDouble.residualOnlySuccesses == 0);
  REQUIRE(localizedDouble.denominatorFailures == 0);
  REQUIRE(localizedDouble.maxIterations == 0);
  REQUIRE(localizedDouble.otherFailures == 0);

  // Domain localization prevents silent convergence to the root at 0.75,
  // but raw secant is still allowed to report a structured domain failure.
  ScalarRootOptions localOptions;
  localOptions.residualTolerance = 1e-14;
  localOptions.maxIterations = 200;
  localOptions.enforceDomain = true;
  localOptions.lowerBound = 0.05;
  localOptions.upperBound = 0.45;
  const auto rejected =
      secantRootResult(doubleAndSimpleRoot, 0.06, 0.38, localOptions);
  REQUIRE_FALSE(rejected.converged());
  REQUIRE(rejected.status == ScalarRootStatus::OutsideDomain);
}

TEST_CASE("Export controlled root-finding figure data",
          "[.thesis-figure-export]") {
  const char* rawDirectory = std::getenv("MARS_THESIS_FIGURE_DATA_DIR");
  REQUIRE(rawDirectory != nullptr);
  const std::filesystem::path directory(rawDirectory);
  std::filesystem::create_directories(directory);

  std::ofstream basin(directory / "secant-attraction-basins.csv");
  REQUIRE(basin.is_open());
  basin << "case_id,root_list,target_root,sample_lower,sample_upper,"
           "domain_lower,domain_upper,sample_count,first_index,second_index,"
           "x0,x1,status,root_class,iterations,x,fx,target_parameter_error,"
           "inside_domain\n";
  const Polynomial<4, Real> simple{-0.09375, 0.6875, -1.5, 1};
  const Polynomial<4, Real> mixed{-0.046875, 0.4375, -1.25, 1};
  const std::vector<Real> simpleRoots{0.25, 0.5, 0.75};
  const std::vector<Real> mixedRoots{0.25, 0.75};
  const auto simpleGlobal = scanSecantBasins(
      simple, simpleRoots, 0, 1, 0, 1, 20, "simple-global", 0.5, &basin);
  const auto mixedGlobal = scanSecantBasins(
      mixed, mixedRoots, 0, 1, 0, 1, 20, "mixed-global", 0.25, &basin);
  const auto simpleLocal = scanSecantBasins(
      simple, simpleRoots, 0.35, 0.65, 0.35, 0.65, 20, "simple-local", 0.5,
      &basin);
  const auto mixedLocal = scanSecantBasins(
      mixed, mixedRoots, 0.05, 0.45, 0.05, 0.45, 20, "mixed-local", 0.25,
      &basin);
  REQUIRE(simpleGlobal.convergedByRoot == std::vector<int>{96, 134, 96});
  REQUIRE(simpleGlobal.outsideDomain == 54);
  REQUIRE(mixedGlobal.convergedByRoot == std::vector<int>{194, 94});
  REQUIRE(mixedGlobal.outsideDomain == 92);
  REQUIRE(simpleLocal.convergedByRoot == std::vector<int>{0, 364, 0});
  REQUIRE(simpleLocal.outsideDomain == 16);
  REQUIRE(mixedLocal.convergedByRoot == std::vector<int>{279, 0});
  REQUIRE(mixedLocal.outsideDomain == 101);

  std::ofstream stopping(directory / "root-stopping-multiplicity-scale.csv");
  REQUIRE(stopping.is_open());
  stopping << "policy,multiplicity,scale,residual_tolerance,status,iterations,"
               "x,fx,parameter_error,zero_iteration,parameter_accepted\n";
  const auto absolute =
      scanResidualScaleAndMultiplicity(false, "absolute", &stopping);
  const auto normalized = scanResidualScaleAndMultiplicity(
      true, "scale-normalized", &stopping);
  REQUIRE(absolute.zeroIteration == 15);
  REQUIRE(absolute.parameterAccepted == 3);
  REQUIRE(normalized.zeroIteration == 0);
  REQUIRE(normalized.parameterAccepted == 5);
  REQUIRE(normalized.scaleStatusMismatches == 0);
  REQUIRE(normalized.scaleIterationMismatches == 0);
  REQUIRE(normalized.parameterClassMismatches == 0);
}
