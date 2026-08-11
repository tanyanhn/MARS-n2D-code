#ifndef ROOT_FINDING_H
#define ROOT_FINDING_H

#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <vector>

#include "Config.h"

enum class ScalarRootMethod { BacktrackingNewton, Secant };

enum class ScalarRootStrategy { LegacyNewton, EndpointSecantNewtonFallback };

inline const char *scalarRootStrategyName(
    ScalarRootStrategy strategy) noexcept {
  switch (strategy) {
    case ScalarRootStrategy::LegacyNewton:
      return "legacy";
    case ScalarRootStrategy::EndpointSecantNewtonFallback:
      return "hybrid";
  }
  return "unknown";
}

inline ScalarRootStrategy scalarRootStrategyFromEnvironment() noexcept {
  const char *value = std::getenv("MARS_ROOT_STRATEGY");
  if (value != nullptr &&
      (std::strcmp(value, "hybrid") == 0 ||
       std::strcmp(value, "endpoint_secant_newton_fallback") == 0))
    return ScalarRootStrategy::EndpointSecantNewtonFallback;
  return ScalarRootStrategy::LegacyNewton;
}

inline std::atomic<ScalarRootStrategy> &scalarRootStrategyStorage() {
  static std::atomic<ScalarRootStrategy> strategy{
      scalarRootStrategyFromEnvironment()};
  return strategy;
}

inline ScalarRootStrategy scalarRootStrategy() noexcept {
  return scalarRootStrategyStorage().load(std::memory_order_acquire);
}

inline void setScalarRootStrategy(ScalarRootStrategy strategy) noexcept {
  scalarRootStrategyStorage().store(strategy, std::memory_order_release);
}

inline const char *scalarRootMethodName(ScalarRootMethod method) noexcept {
  switch (method) {
    case ScalarRootMethod::BacktrackingNewton:
      return "backtracking_newton";
    case ScalarRootMethod::Secant:
      return "secant";
  }
  return "unknown";
}

enum class ScalarRootCallSite {
  Unspecified,
  GridLineSpline,
  PointLocation,
  CurveComparison,
  XorAreaVertical,
  XorAreaHorizontal,
  XorAreaGeneral
};

inline const char *scalarRootCallSiteName(
    ScalarRootCallSite callSite) noexcept {
  switch (callSite) {
    case ScalarRootCallSite::Unspecified:
      return "unspecified";
    case ScalarRootCallSite::GridLineSpline:
      return "grid_line_spline";
    case ScalarRootCallSite::PointLocation:
      return "point_location";
    case ScalarRootCallSite::CurveComparison:
      return "curve_comparison";
    case ScalarRootCallSite::XorAreaVertical:
      return "xor_area_vertical";
    case ScalarRootCallSite::XorAreaHorizontal:
      return "xor_area_horizontal";
    case ScalarRootCallSite::XorAreaGeneral:
      return "xor_area_general";
  }
  return "unknown";
}

inline bool scalarRootCallSiteSupportsHybrid(
    ScalarRootCallSite callSite) noexcept {
  return callSite == ScalarRootCallSite::GridLineSpline ||
         callSite == ScalarRootCallSite::PointLocation;
}

enum class ScalarRootAuditDomainSource { Unspecified, MonotonicCurvePiece };

inline const char *scalarRootAuditDomainSourceName(
    ScalarRootAuditDomainSource source) noexcept {
  switch (source) {
    case ScalarRootAuditDomainSource::Unspecified:
      return "unspecified";
    case ScalarRootAuditDomainSource::MonotonicCurvePiece:
      return "monotonic_curve_piece";
  }
  return "unknown";
}

enum class ScalarRootAuditInitialSource {
  Unspecified,
  SegmentMidpoint,
  LowerToleranceOffset,
  UpperToleranceOffset
};

inline const char *scalarRootAuditInitialSourceName(
    ScalarRootAuditInitialSource source) noexcept {
  switch (source) {
    case ScalarRootAuditInitialSource::Unspecified:
      return "unspecified";
    case ScalarRootAuditInitialSource::SegmentMidpoint:
      return "segment_midpoint";
    case ScalarRootAuditInitialSource::LowerToleranceOffset:
      return "lower_tolerance_offset";
    case ScalarRootAuditInitialSource::UpperToleranceOffset:
      return "upper_tolerance_offset";
  }
  return "unknown";
}

struct ScalarRootAuditMetadata {
  std::uint64_t candidateId = 0;
  int curveIndex = -1;
  int segmentIndex = -1;
  int queryIndex = -1;
  int coordinateIndex = -1;
  int discreteIndex = std::numeric_limits<int>::min();
  int attemptIndex = 0;
  ScalarRootAuditDomainSource domainSource =
      ScalarRootAuditDomainSource::Unspecified;
  ScalarRootAuditInitialSource initialSource =
      ScalarRootAuditInitialSource::Unspecified;
  bool hasPrimaryTarget = false;
  long double primaryTarget = std::numeric_limits<long double>::quiet_NaN();
  std::vector<long double> auxiliaryCoefficients;
  bool hasAuxiliaryTarget = false;
  long double auxiliaryTarget = std::numeric_limits<long double>::quiet_NaN();
};

inline std::uint64_t nextScalarRootAuditCandidateId() noexcept {
  static std::atomic<std::uint64_t> candidateId{0};
  return candidateId.fetch_add(1, std::memory_order_relaxed) + 1;
}

enum class ScalarRootLegacyStatus { Returned, Threw };

inline const char *scalarRootLegacyStatusName(
    ScalarRootLegacyStatus status) noexcept {
  switch (status) {
    case ScalarRootLegacyStatus::Returned:
      return "returned";
    case ScalarRootLegacyStatus::Threw:
      return "threw";
  }
  return "unknown";
}

struct ScalarRootAuditRecord {
  ScalarRootCallSite callSite = ScalarRootCallSite::Unspecified;
  ScalarRootAuditMetadata metadata;
  int coefficientCount = 0;
  std::vector<long double> coefficients;
  Real initialValue = std::numeric_limits<Real>::quiet_NaN();
  Real residualTolerance = newtonTol();
  int maxIterations = newtonMaxIter();
  bool hasExpectedDomain = false;
  Real lowerBound = -std::numeric_limits<Real>::infinity();
  Real upperBound = std::numeric_limits<Real>::infinity();
  ScalarRootLegacyStatus legacyStatus = ScalarRootLegacyStatus::Returned;
  Real legacyX = std::numeric_limits<Real>::quiet_NaN();
  long double legacyFx = std::numeric_limits<long double>::quiet_NaN();
};

using ScalarRootAuditObserver = void (*)(const ScalarRootAuditRecord &);

inline std::atomic<ScalarRootAuditObserver> &scalarRootAuditObserverStorage() {
  static std::atomic<ScalarRootAuditObserver> observer{nullptr};
  return observer;
}

inline void setScalarRootAuditObserver(
    ScalarRootAuditObserver observer) noexcept {
  scalarRootAuditObserverStorage().store(observer, std::memory_order_release);
}

inline ScalarRootAuditObserver scalarRootAuditObserver() noexcept {
  return scalarRootAuditObserverStorage().load(std::memory_order_acquire);
}

inline void notifyScalarRootAudit(
    const ScalarRootAuditRecord &record) noexcept {
  const auto observer = scalarRootAuditObserver();
  if (observer == nullptr) return;
  try {
    observer(record);
  } catch (...) {
    // Auditing must never change the behavior of the production root call.
  }
}

enum class ScalarRootStatus {
  Converged,
  MaxIterations,
  MaxBacktracks,
  DerivativeTooSmall,
  SecantDenominatorTooSmall,
  NonFiniteValue,
  OutsideDomain
};

inline const char *scalarRootStatusName(ScalarRootStatus status) noexcept {
  switch (status) {
    case ScalarRootStatus::Converged:
      return "converged";
    case ScalarRootStatus::MaxIterations:
      return "max_iterations";
    case ScalarRootStatus::MaxBacktracks:
      return "max_backtracks";
    case ScalarRootStatus::DerivativeTooSmall:
      return "derivative_too_small";
    case ScalarRootStatus::SecantDenominatorTooSmall:
      return "secant_denominator_too_small";
    case ScalarRootStatus::NonFiniteValue:
      return "non_finite_value";
    case ScalarRootStatus::OutsideDomain:
      return "outside_domain";
  }
  return "unknown";
}

struct ScalarRootOptions {
  Real residualTolerance = newtonTol();
  Real derivativeTolerance = 0;
  Real secantDenominatorTolerance = 0;
  int maxIterations = newtonMaxIter();
  int maxBacktracks = static_cast<int>(newtonSubCount());
  bool enforceDomain = false;
  Real lowerBound = -std::numeric_limits<Real>::infinity();
  Real upperBound = std::numeric_limits<Real>::infinity();
  bool recordTrace = false;
};

struct ScalarRootIteration {
  int iteration = 0;
  Real x = std::numeric_limits<Real>::quiet_NaN();
  Real fx = std::numeric_limits<Real>::quiet_NaN();
  Real step = std::numeric_limits<Real>::quiet_NaN();
  Real slope = std::numeric_limits<Real>::quiet_NaN();
  int backtracks = 0;
};

struct ScalarRootResult {
  ScalarRootMethod method = ScalarRootMethod::BacktrackingNewton;
  ScalarRootStatus status = ScalarRootStatus::MaxIterations;
  Real x = std::numeric_limits<Real>::quiet_NaN();
  Real fx = std::numeric_limits<Real>::quiet_NaN();
  int iterations = 0;
  int functionEvaluations = 0;
  int derivativeEvaluations = 0;
  int backtracks = 0;
  std::vector<ScalarRootIteration> trace;

  [[nodiscard]] bool converged() const noexcept {
    return status == ScalarRootStatus::Converged;
  }
};

struct ScalarRootFallbackResult {
  ScalarRootResult secant;
  ScalarRootResult newton;
  bool usedNewtonFallback = false;

  [[nodiscard]] const ScalarRootResult &finalResult() const noexcept {
    return usedNewtonFallback ? newton : secant;
  }

  [[nodiscard]] bool converged() const noexcept {
    return finalResult().converged();
  }

  [[nodiscard]] int iterations() const noexcept {
    return secant.iterations + (usedNewtonFallback ? newton.iterations : 0);
  }

  [[nodiscard]] int functionEvaluations() const noexcept {
    return secant.functionEvaluations +
           (usedNewtonFallback ? newton.functionEvaluations : 0);
  }

  [[nodiscard]] int derivativeEvaluations() const noexcept {
    return usedNewtonFallback ? newton.derivativeEvaluations : 0;
  }

  [[nodiscard]] int backtracks() const noexcept {
    return usedNewtonFallback ? newton.backtracks : 0;
  }
};

inline bool scalarRootInDomain(Real x,
                               const ScalarRootOptions &options) noexcept {
  return !options.enforceDomain ||
         (x >= options.lowerBound && x <= options.upperBound);
}

template <class T_Func, class T_Der>
ScalarRootResult backtrackingNewtonResult(
    const T_Func &f, const T_Der &df, Real x0,
    const ScalarRootOptions &options = ScalarRootOptions()) {
  ScalarRootResult result;
  result.method = ScalarRootMethod::BacktrackingNewton;
  result.x = x0;

  if (!scalarRootInDomain(x0, options)) {
    result.status = ScalarRootStatus::OutsideDomain;
    return result;
  }

  Real fx = f(x0);
  ++result.functionEvaluations;
  result.fx = fx;
  if (!std::isfinite(fx)) {
    result.status = ScalarRootStatus::NonFiniteValue;
    return result;
  }
  if (std::abs(fx) <= options.residualTolerance) {
    result.status = ScalarRootStatus::Converged;
    return result;
  }

  for (int iteration = 1; iteration <= options.maxIterations; ++iteration) {
    const Real dfx = df(x0);
    ++result.derivativeEvaluations;
    if (!std::isfinite(dfx)) {
      result.status = ScalarRootStatus::NonFiniteValue;
      return result;
    }
    if (std::abs(dfx) <= options.derivativeTolerance) {
      result.status = ScalarRootStatus::DerivativeTooSmall;
      return result;
    }

    const Real newtonStep = fx / dfx;
    if (!std::isfinite(newtonStep)) {
      result.status = ScalarRootStatus::NonFiniteValue;
      return result;
    }

    bool accepted = false;
    bool sawInDomainTrial = false;
    bool sawFiniteTrial = false;
    Real acceptedX = x0;
    Real acceptedFx = fx;
    Real acceptedStep = 0;
    int acceptedBacktracks = 0;
    Real trialStep = newtonStep;

    for (int backtracks = 0; backtracks <= options.maxBacktracks;
         ++backtracks) {
      const Real trialX = x0 - trialStep;
      if (scalarRootInDomain(trialX, options)) {
        sawInDomainTrial = true;
        const Real trialFx = f(trialX);
        ++result.functionEvaluations;
        if (std::isfinite(trialFx)) {
          sawFiniteTrial = true;
          if (std::abs(trialFx) < std::abs(fx)) {
            accepted = true;
            acceptedX = trialX;
            acceptedFx = trialFx;
            acceptedStep = trialStep;
            acceptedBacktracks = backtracks;
            break;
          }
        }
      }
      trialStep /= 2;
    }

    if (!accepted) {
      if (!sawInDomainTrial)
        result.status = ScalarRootStatus::OutsideDomain;
      else if (!sawFiniteTrial)
        result.status = ScalarRootStatus::NonFiniteValue;
      else
        result.status = ScalarRootStatus::MaxBacktracks;
      return result;
    }

    x0 = acceptedX;
    fx = acceptedFx;
    result.x = x0;
    result.fx = fx;
    result.iterations = iteration;
    result.backtracks += acceptedBacktracks;
    if (options.recordTrace) {
      result.trace.push_back(ScalarRootIteration{
          iteration, x0, fx, acceptedStep, dfx, acceptedBacktracks});
    }
    if (std::abs(fx) <= options.residualTolerance) {
      result.status = ScalarRootStatus::Converged;
      return result;
    }
  }

  result.status = ScalarRootStatus::MaxIterations;
  return result;
}

template <class T_Func>
ScalarRootResult secantResult(
    const T_Func &f, Real x0, Real x1,
    const ScalarRootOptions &options = ScalarRootOptions()) {
  ScalarRootResult result;
  result.method = ScalarRootMethod::Secant;
  result.x = x1;

  if (!scalarRootInDomain(x0, options) || !scalarRootInDomain(x1, options)) {
    result.status = ScalarRootStatus::OutsideDomain;
    return result;
  }

  Real f0 = f(x0);
  Real f1 = f(x1);
  result.functionEvaluations = 2;
  result.fx = f1;
  if (!std::isfinite(f0) || !std::isfinite(f1)) {
    result.status = ScalarRootStatus::NonFiniteValue;
    return result;
  }
  if (std::abs(f1) <= options.residualTolerance) {
    result.status = ScalarRootStatus::Converged;
    return result;
  }
  if (std::abs(f0) <= options.residualTolerance) {
    result.x = x0;
    result.fx = f0;
    result.status = ScalarRootStatus::Converged;
    return result;
  }

  for (int iteration = 1; iteration <= options.maxIterations; ++iteration) {
    const Real denominator = f1 - f0;
    if (!std::isfinite(denominator)) {
      result.status = ScalarRootStatus::NonFiniteValue;
      return result;
    }
    if (std::abs(denominator) <= options.secantDenominatorTolerance) {
      result.status = ScalarRootStatus::SecantDenominatorTooSmall;
      return result;
    }

    const Real step = f1 * (x1 - x0) / denominator;
    const Real x2 = x1 - step;
    if (!std::isfinite(step) || !std::isfinite(x2)) {
      result.status = ScalarRootStatus::NonFiniteValue;
      return result;
    }
    if (!scalarRootInDomain(x2, options)) {
      result.status = ScalarRootStatus::OutsideDomain;
      return result;
    }

    const Real f2 = f(x2);
    ++result.functionEvaluations;
    if (!std::isfinite(f2)) {
      result.status = ScalarRootStatus::NonFiniteValue;
      return result;
    }

    result.x = x2;
    result.fx = f2;
    result.iterations = iteration;
    if (options.recordTrace) {
      const Real deltaX = x1 - x0;
      const Real slope = deltaX == 0 ? std::numeric_limits<Real>::quiet_NaN()
                                     : denominator / deltaX;
      result.trace.push_back(
          ScalarRootIteration{iteration, x2, f2, step, slope, 0});
    }
    if (std::abs(f2) <= options.residualTolerance) {
      result.status = ScalarRootStatus::Converged;
      return result;
    }

    x0 = x1;
    f0 = f1;
    x1 = x2;
    f1 = f2;
  }

  result.status = ScalarRootStatus::MaxIterations;
  return result;
}

template <class T_Func, class T_Der>
ScalarRootFallbackResult secantNewtonFallbackResult(
    const T_Func &f, const T_Der &df, Real secantX0, Real secantX1,
    Real newtonX0, const ScalarRootOptions &secantOptions,
    const ScalarRootOptions &newtonOptions) {
  ScalarRootFallbackResult result;
  result.secant = secantResult(f, secantX0, secantX1, secantOptions);
  if (result.secant.converged()) return result;

  result.usedNewtonFallback = true;
  result.newton = backtrackingNewtonResult(f, df, newtonX0, newtonOptions);
  return result;
}

#endif  // ROOT_FINDING_H
