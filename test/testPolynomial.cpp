#include "Core/Polynomial.h"
#include "testHeader.h"

Real localTol = 1e-12;

namespace {
ScalarRootAuditRecord observedRootCall;
int observedRootCallCount = 0;

void captureRootCall(const ScalarRootAuditRecord& record) {
  observedRootCall = record;
  ++observedRootCallCount;
}

void throwingRootObserver(const ScalarRootAuditRecord&) {
  throw std::runtime_error("observer failure");
}

class ScalarRootStrategyGuard {
 public:
  explicit ScalarRootStrategyGuard(ScalarRootStrategy strategy)
      : previous_(scalarRootStrategy()) {
    setScalarRootStrategy(strategy);
  }

  ~ScalarRootStrategyGuard() { setScalarRootStrategy(previous_); }

 private:
  ScalarRootStrategy previous_;
};
}  // namespace

TEST_CASE("Polynomial::translate", "[Poly][Op]") {
  constexpr int Order = 4;
  constexpr int l = -10, r = 20;
  Polynomial<Order, Real> f, g;

  constexpr int tests = 100;
  for (int k = 0; k < tests; ++k) {
    for (int i = 0; i < Order; ++i) {
      f[i] = Generator::randomCreateReal<l, r>();
    }
    Real x = Generator::randomCreateReal<l, r>();
    Real x0 = Generator::randomCreateReal<l, r>();

    Real y = x - x0;
    g = f.translate(x0);
    REQUIRE(std::fabs(g(y) - f(x)) < localTol);

    y = x0 - x;
    g = f.translate(x0, true);
    REQUIRE(std::fabs(g(y) - f(x)) < localTol);

    REQUIRE(std::fabs((-f + f * 1)(x)) < localTol);
  }
}

TEST_CASE("Structured scalar root finding", "[Poly][RootFinding]") {
  ScalarRootOptions options;
  options.residualTolerance = 1e-12;
  options.maxIterations = 100;
  options.maxBacktracks = 50;
  options.recordTrace = true;

  SECTION("backtracking Newton converges to a simple root") {
    Polynomial<3, Real> polynomial{-2, 0, 1};
    const auto result = rootResult(polynomial, 1, options);
    REQUIRE(result.converged());
    REQUIRE(result.method == ScalarRootMethod::BacktrackingNewton);
    REQUIRE(std::abs(result.x - std::sqrt(2.0)) < 1e-10);
    REQUIRE(std::abs(result.fx) <= options.residualTolerance);
    REQUIRE(result.functionEvaluations >= result.iterations + 1);
    REQUIRE(result.derivativeEvaluations == result.iterations);
    REQUIRE(result.trace.size() == static_cast<size_t>(result.iterations));
  }

  SECTION("backtracking Newton converges to a double root") {
    Polynomial<3, Real> polynomial{1, -2, 1};
    const auto result = rootResult(polynomial, 2, options);
    REQUIRE(result.converged());
    REQUIRE(std::abs(result.x - 1) < 2e-6);
    REQUIRE(std::abs(result.fx) <= options.residualTolerance);
  }

  SECTION("backtracking Newton converges linearly to a triple root") {
    Polynomial<4, Real> polynomial{-1, 3, -3, 1};
    const auto result = rootResult(polynomial, 2, options);
    REQUIRE(result.converged());
    REQUIRE(std::abs(result.x - 1) < 1e-4);
    REQUIRE(std::abs(result.fx) <= options.residualTolerance);
    REQUIRE(result.iterations > 10);
  }

  SECTION("backtracking Newton reports a zero derivative") {
    Polynomial<3, Real> polynomial{1, 0, 1};
    const auto result = rootResult(polynomial, 0, options);
    REQUIRE_FALSE(result.converged());
    REQUIRE(result.status == ScalarRootStatus::DerivativeTooSmall);
    REQUIRE(result.derivativeEvaluations == 1);
  }

  SECTION("backtracking Newton reports exhausted backtracking") {
    const auto function = [](Real x) { return x; };
    const auto nonDescentDerivative = [](Real) { return -1; };
    options.maxBacktracks = 5;
    const auto result =
        backtrackingNewtonResult(function, nonDescentDerivative, 1, options);
    REQUIRE_FALSE(result.converged());
    REQUIRE(result.status == ScalarRootStatus::MaxBacktracks);
    REQUIRE(result.functionEvaluations == 7);
  }

  SECTION("backtracking Newton enforces the local parameter domain") {
    const auto function = [](Real x) { return x - 2; };
    const auto derivative = [](Real) { return 1; };
    options.enforceDomain = true;
    options.lowerBound = 0;
    options.upperBound = 1;
    options.maxBacktracks = 0;
    const auto result =
        backtrackingNewtonResult(function, derivative, 0.5, options);
    REQUIRE_FALSE(result.converged());
    REQUIRE(result.status == ScalarRootStatus::OutsideDomain);
    REQUIRE(result.functionEvaluations == 1);
  }

  SECTION("secant converges to a simple root") {
    Polynomial<3, Real> polynomial{-2, 0, 1};
    const auto result = secantRootResult(polynomial, 1, 2, options);
    REQUIRE(result.converged());
    REQUIRE(result.method == ScalarRootMethod::Secant);
    REQUIRE(std::abs(result.x - std::sqrt(2.0)) < 1e-10);
    REQUIRE(std::abs(result.fx) <= options.residualTolerance);
    REQUIRE(result.functionEvaluations == result.iterations + 2);
    REQUIRE(result.derivativeEvaluations == 0);
  }

  SECTION("secant converges to a double root") {
    Polynomial<3, Real> polynomial{1, -2, 1};
    const auto result = secantRootResult(polynomial, 2, 1.5, options);
    REQUIRE(result.converged());
    REQUIRE(std::abs(result.x - 1) < 2e-6);
    REQUIRE(std::abs(result.fx) <= options.residualTolerance);
    REQUIRE(result.iterations > 1);
  }

  SECTION("secant converges slowly to a triple root") {
    Polynomial<4, Real> polynomial{-1, 3, -3, 1};
    const auto result = secantRootResult(polynomial, 2, 1.5, options);
    REQUIRE(result.converged());
    REQUIRE(std::abs(result.fx) <= options.residualTolerance);
    REQUIRE(std::abs(result.x - 1) < 1e-4);
    REQUIRE(std::abs(result.x - 1) > 1e-6);
    REQUIRE(result.iterations > 25);
  }

  SECTION("secant accepts an endpoint root without iteration") {
    Polynomial<3, Real> polynomial{0, -2, 1};
    const auto result = secantRootResult(polynomial, 0, 3, options);
    REQUIRE(result.converged());
    REQUIRE(result.x == 0);
    REQUIRE(result.fx == 0);
    REQUIRE(result.iterations == 0);
    REQUIRE(result.functionEvaluations == 2);
  }

  SECTION(
      "a zero polynomial satisfies residual but does not certify isolation") {
    Polynomial<2, Real> polynomial{0, 0};
    const auto result = secantRootResult(polynomial, -1, 1, options);
    REQUIRE(result.converged());
    REQUIRE(result.x == 1);
    REQUIRE(result.fx == 0);
    REQUIRE(result.iterations == 0);
  }

  SECTION("a nonzero constant reports an undefined secant slope") {
    Polynomial<1, Real> polynomial{1};
    const auto result = secantRootResult(polynomial, -1, 1, options);
    REQUIRE_FALSE(result.converged());
    REQUIRE(result.status == ScalarRootStatus::SecantDenominatorTooSmall);
    REQUIRE(result.iterations == 0);
  }

  SECTION("a small budget exposes slow multiple-root convergence") {
    Polynomial<4, Real> polynomial{-1, 3, -3, 1};
    options.residualTolerance = 1e-30;
    options.maxIterations = 2;
    const auto result = secantRootResult(polynomial, 2, 1.5, options);
    REQUIRE_FALSE(result.converged());
    REQUIRE(result.status == ScalarRootStatus::MaxIterations);
    REQUIRE(result.iterations == options.maxIterations);
  }

  SECTION("secant reports equal function values") {
    Polynomial<3, Real> polynomial{1, 0, 1};
    const auto result = secantRootResult(polynomial, -1, 1, options);
    REQUIRE_FALSE(result.converged());
    REQUIRE(result.status == ScalarRootStatus::SecantDenominatorTooSmall);
    REQUIRE(result.iterations == 0);
  }

  SECTION("secant reports identical initial values") {
    Polynomial<2, Real> polynomial{-1, 1};
    const auto result = secantRootResult(polynomial, 2, 2, options);
    REQUIRE_FALSE(result.converged());
    REQUIRE(result.status == ScalarRootStatus::SecantDenominatorTooSmall);
    REQUIRE(result.functionEvaluations == 2);
  }

  SECTION("secant enforces the local parameter domain") {
    Polynomial<3, Real> polynomial{-2, 0, 1};
    options.enforceDomain = true;
    options.lowerBound = 0;
    options.upperBound = 1;
    const auto result = secantRootResult(polynomial, 0, 1, options);
    REQUIRE_FALSE(result.converged());
    REQUIRE(result.status == ScalarRootStatus::OutsideDomain);
  }

  SECTION("non-finite values are reported") {
    const auto nonFinite = [](Real) {
      return std::numeric_limits<Real>::infinity();
    };
    const auto result = secantResult(nonFinite, 0, 1, options);
    REQUIRE_FALSE(result.converged());
    REQUIRE(result.status == ScalarRootStatus::NonFiniteValue);
  }

  SECTION("zero iteration budget is reported") {
    Polynomial<2, Real> polynomial{-1, 1};
    options.maxIterations = 0;
    const auto result = secantRootResult(polynomial, 2, 3, options);
    REQUIRE_FALSE(result.converged());
    REQUIRE(result.status == ScalarRootStatus::MaxIterations);
  }

  SECTION("secant success bypasses the Newton fallback") {
    Polynomial<3, Real> polynomial{-2, 0, 1};
    const auto derivative = polynomial.der();
    const auto result = secantNewtonFallbackResult(polynomial, derivative, 1, 2,
                                                   1.5, options, options);
    REQUIRE(result.converged());
    REQUIRE_FALSE(result.usedNewtonFallback);
    REQUIRE(result.finalResult().method == ScalarRootMethod::Secant);
    REQUIRE(result.derivativeEvaluations() == 0);
    REQUIRE(result.functionEvaluations() == result.secant.functionEvaluations);
  }

  SECTION("a secant denominator failure falls back to Newton") {
    Polynomial<3, Real> polynomial{-1, 0, 1};
    const auto derivative = polynomial.der();
    const auto result = secantNewtonFallbackResult(polynomial, derivative, -2,
                                                   2, 1.5, options, options);
    REQUIRE(result.converged());
    REQUIRE(result.usedNewtonFallback);
    REQUIRE(result.secant.status ==
            ScalarRootStatus::SecantDenominatorTooSmall);
    REQUIRE(result.newton.converged());
    REQUIRE(result.finalResult().method ==
            ScalarRootMethod::BacktrackingNewton);
    REQUIRE(result.functionEvaluations() ==
            result.secant.functionEvaluations +
                result.newton.functionEvaluations);
    REQUIRE(result.derivativeEvaluations() ==
            result.newton.derivativeEvaluations);
  }

  SECTION("the fallback preserves both failure states") {
    Polynomial<3, Real> polynomial{1, 0, 1};
    const auto derivative = polynomial.der();
    const auto result = secantNewtonFallbackResult(polynomial, derivative, -1,
                                                   1, 0, options, options);
    REQUIRE_FALSE(result.converged());
    REQUIRE(result.usedNewtonFallback);
    REQUIRE(result.secant.status ==
            ScalarRootStatus::SecantDenominatorTooSmall);
    REQUIRE(result.newton.status == ScalarRootStatus::DerivativeTooSmall);
    REQUIRE(result.finalResult().status ==
            ScalarRootStatus::DerivativeTooSmall);
  }

  SECTION("the recorded endpoint overshoot falls back to legacy-style Newton") {
    Polynomial<4, Real> polynomial{
        -1.44800046752990851928e-06, 0.0155187050594431663608,
        -14.0574862296960070296, 276.565767559580990564};
    const auto derivative = polynomial.der();
    ScalarRootOptions secantOptions;
    secantOptions.residualTolerance = 2e-16;
    secantOptions.maxIterations = 200;
    secantOptions.enforceDomain = true;
    secantOptions.lowerBound = 0;
    secantOptions.upperBound = 0.000561269596850459120616;
    ScalarRootOptions newtonOptions = secantOptions;
    newtonOptions.enforceDomain = false;

    const auto result = secantNewtonFallbackResult(
        polynomial, derivative, secantOptions.lowerBound,
        secantOptions.upperBound, 0.000280634798425229560308, secantOptions,
        newtonOptions);
    REQUIRE(result.usedNewtonFallback);
    REQUIRE(result.secant.status == ScalarRootStatus::OutsideDomain);
    REQUIRE(result.newton.converged());
    REQUIRE(result.converged());
    REQUIRE(std::abs(result.finalResult().x - 0.000102873946068592325145) <
            1e-15);
    REQUIRE(std::abs(result.finalResult().fx) <=
            newtonOptions.residualTolerance);
    REQUIRE(result.functionEvaluations() ==
            result.secant.functionEvaluations +
                result.newton.functionEvaluations);
  }

  SECTION("legacy root API remains available") {
    Polynomial<2, Real> polynomial{-1, 1};
    REQUIRE(std::abs(root(polynomial, 2, 1e-12, 10) - 1) < 1e-12);
  }

  SECTION("configured strategy only enables hybrid at approved call sites") {
    Polynomial<3, Real> polynomial{2, -3, 1};
    ScalarRootStrategyGuard strategy(
        ScalarRootStrategy::EndpointSecantNewtonFallback);

    const Real gridRoot =
        configuredRoot(polynomial, 1.9, 1e-12, 100,
                       ScalarRootCallSite::GridLineSpline, 0.5, 1.5);
    const Real xorRoot =
        configuredRoot(polynomial, 1.9, 1e-12, 100,
                       ScalarRootCallSite::XorAreaGeneral, 0.5, 1.5);

    REQUIRE(std::abs(gridRoot - 1) < 1e-10);
    REQUIRE(std::abs(xorRoot - 2) < 1e-10);
  }

  SECTION("configured hybrid falls back to legacy-style Newton") {
    Polynomial<4, Real> polynomial{
        -1.44800046752990851928e-06, 0.0155187050594431663608,
        -14.0574862296960070296, 276.565767559580990564};
    ScalarRootStrategyGuard strategy(
        ScalarRootStrategy::EndpointSecantNewtonFallback);

    const Real value = configuredRoot(
        polynomial, 0.000280634798425229560308, 2e-16, 200,
        ScalarRootCallSite::GridLineSpline, 0, 0.000561269596850459120616);

    REQUIRE(std::abs(value - 0.000102873946068592325145) < 1e-15);
  }

  SECTION("audit mode preserves the legacy reference under hybrid config") {
    Polynomial<3, Real> polynomial{2, -3, 1};
    ScalarRootStrategyGuard strategy(
        ScalarRootStrategy::EndpointSecantNewtonFallback);
    observedRootCallCount = 0;
    const auto previousObserver = scalarRootAuditObserver();
    setScalarRootAuditObserver(&captureRootCall);
    const Real value =
        configuredRoot(polynomial, 1.9, 1e-12, 100,
                       ScalarRootCallSite::GridLineSpline, 0.5, 1.5);
    setScalarRootAuditObserver(previousObserver);

    REQUIRE(std::abs(value - 2) < 1e-10);
    REQUIRE(observedRootCallCount == 1);
    REQUIRE(observedRootCall.legacyStatus == ScalarRootLegacyStatus::Returned);
  }

  SECTION("opt-in audit observer captures an unchanged legacy call") {
    Polynomial<2, Real> polynomial{-1, 1};
    observedRootCallCount = 0;
    const auto previousObserver = scalarRootAuditObserver();
    setScalarRootAuditObserver(&captureRootCall);
    const Real value = auditedRoot(polynomial, 2, 1e-12, 10,
                                   ScalarRootCallSite::GridLineSpline, 0, 3);
    setScalarRootAuditObserver(previousObserver);

    REQUIRE(value == 1);
    REQUIRE(observedRootCallCount == 1);
    REQUIRE(observedRootCall.callSite == ScalarRootCallSite::GridLineSpline);
    REQUIRE(observedRootCall.coefficientCount == 2);
    REQUIRE(observedRootCall.coefficients == std::vector<long double>{-1, 1});
    REQUIRE(observedRootCall.initialValue == 2);
    REQUIRE(observedRootCall.residualTolerance == 1e-12);
    REQUIRE(observedRootCall.maxIterations == 10);
    REQUIRE(observedRootCall.hasExpectedDomain);
    REQUIRE(observedRootCall.lowerBound == 0);
    REQUIRE(observedRootCall.upperBound == 3);
    REQUIRE(observedRootCall.legacyStatus == ScalarRootLegacyStatus::Returned);
    REQUIRE(observedRootCall.legacyX == value);
    REQUIRE(observedRootCall.legacyFx == 0);
  }

  SECTION("audit metadata preserves candidate and auxiliary geometry") {
    Polynomial<2, Real> polynomial{-1, 1};
    ScalarRootAuditMetadata metadata;
    metadata.candidateId = 13;
    metadata.curveIndex = 3;
    metadata.segmentIndex = 5;
    metadata.queryIndex = 7;
    metadata.coordinateIndex = 0;
    metadata.discreteIndex = 11;
    metadata.attemptIndex = 1;
    metadata.domainSource = ScalarRootAuditDomainSource::MonotonicCurvePiece;
    metadata.initialSource = ScalarRootAuditInitialSource::LowerToleranceOffset;
    metadata.hasPrimaryTarget = true;
    metadata.primaryTarget = 2.5L;
    metadata.auxiliaryCoefficients = {4.0L, -2.0L};
    metadata.hasAuxiliaryTarget = true;
    metadata.auxiliaryTarget = -0.25L;

    observedRootCallCount = 0;
    const auto previousObserver = scalarRootAuditObserver();
    setScalarRootAuditObserver(&captureRootCall);
    const Real value =
        configuredRoot(polynomial, 2, 1e-12, 10,
                       ScalarRootCallSite::PointLocation, 0, 3, &metadata);
    setScalarRootAuditObserver(previousObserver);

    REQUIRE(value == 1);
    REQUIRE(observedRootCallCount == 1);
    REQUIRE(observedRootCall.metadata.candidateId == 13);
    REQUIRE(observedRootCall.metadata.curveIndex == 3);
    REQUIRE(observedRootCall.metadata.segmentIndex == 5);
    REQUIRE(observedRootCall.metadata.queryIndex == 7);
    REQUIRE(observedRootCall.metadata.coordinateIndex == 0);
    REQUIRE(observedRootCall.metadata.discreteIndex == 11);
    REQUIRE(observedRootCall.metadata.attemptIndex == 1);
    REQUIRE(observedRootCall.metadata.domainSource ==
            ScalarRootAuditDomainSource::MonotonicCurvePiece);
    REQUIRE(observedRootCall.metadata.initialSource ==
            ScalarRootAuditInitialSource::LowerToleranceOffset);
    REQUIRE(observedRootCall.metadata.hasPrimaryTarget);
    REQUIRE(observedRootCall.metadata.primaryTarget == 2.5L);
    REQUIRE(observedRootCall.metadata.auxiliaryCoefficients ==
            std::vector<long double>{4.0L, -2.0L});
    REQUIRE(observedRootCall.metadata.hasAuxiliaryTarget);
    REQUIRE(observedRootCall.metadata.auxiliaryTarget == -0.25L);
  }

  SECTION("observer failures cannot change the legacy result") {
    Polynomial<2, Real> polynomial{-1, 1};
    const auto previousObserver = scalarRootAuditObserver();
    setScalarRootAuditObserver(&throwingRootObserver);
    const Real value = auditedRoot(polynomial, 2, 1e-12, 10,
                                   ScalarRootCallSite::PointLocation, 0, 3);
    setScalarRootAuditObserver(previousObserver);
    REQUIRE(value == 1);
  }
}
