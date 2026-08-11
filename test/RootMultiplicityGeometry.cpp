#include <cmath>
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
