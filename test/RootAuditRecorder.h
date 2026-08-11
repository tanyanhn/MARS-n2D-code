#pragma once

#include <algorithm>
#include <atomic>
#include <cerrno>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <limits>
#include <mutex>
#include <string>

#include "Core/RootFinding.h"

// Test-only recorder. It is enabled only when MARS_ROOT_AUDIT_CSV names an
// output file. The observer records the unchanged legacy result, then evaluates
// candidate algorithms in shadow mode; none of the shadow results are returned
// to production code.
class RootAuditRecorder {
 public:
  RootAuditRecorder() {
    const char *path = std::getenv("MARS_ROOT_AUDIT_CSV");
    if (path == nullptr || *path == '\0') return;

    maxRecords_ = parseMaxRecords(std::getenv("MARS_ROOT_AUDIT_MAX_RECORDS"));
    output_.open(path, std::ios::out | std::ios::trunc);
    if (!output_) return;

    writeHeader();
    activeRecorder().store(this, std::memory_order_release);
    setScalarRootAuditObserver(&RootAuditRecorder::observe);
  }

  RootAuditRecorder(const RootAuditRecorder &) = delete;
  RootAuditRecorder &operator=(const RootAuditRecorder &) = delete;

  ~RootAuditRecorder() {
    if (activeRecorder().load(std::memory_order_acquire) != this) return;
    setScalarRootAuditObserver(nullptr);
    activeRecorder().store(nullptr, std::memory_order_release);
    output_.flush();
  }

 private:
  static constexpr std::size_t defaultMaxRecords_ = 100000;

  static std::atomic<RootAuditRecorder *> &activeRecorder() {
    static std::atomic<RootAuditRecorder *> recorder{nullptr};
    return recorder;
  }

  static std::size_t parseMaxRecords(const char *text) noexcept {
    if (text == nullptr || *text == '\0') return defaultMaxRecords_;
    errno = 0;
    char *end = nullptr;
    const unsigned long long parsed = std::strtoull(text, &end, 10);
    if (errno != 0 || end == text || *end != '\0' || parsed == 0)
      return defaultMaxRecords_;
    return parsed > std::numeric_limits<std::size_t>::max()
               ? std::numeric_limits<std::size_t>::max()
               : static_cast<std::size_t>(parsed);
  }

  static void observe(const ScalarRootAuditRecord &record) noexcept {
    RootAuditRecorder *recorder =
        activeRecorder().load(std::memory_order_acquire);
    if (recorder == nullptr) return;
    try {
      recorder->record(record);
    } catch (...) {
      // Test instrumentation must preserve the production solver behavior.
    }
  }

  static Real evaluate(const std::vector<long double> &coefficients, Real x) {
    long double value = 0;
    for (auto it = coefficients.rbegin(); it != coefficients.rend(); ++it)
      value = value * static_cast<long double>(x) + *it;
    return static_cast<Real>(value);
  }

  static Real evaluateDerivative(const std::vector<long double> &coefficients,
                                 Real x) {
    long double value = 0;
    for (std::size_t i = coefficients.size(); i-- > 1;)
      value = value * static_cast<long double>(x) +
              static_cast<long double>(i) * coefficients[i];
    return static_cast<Real>(value);
  }

  void writeHeader() {
    output_
        << "sequence,call_site,candidate_id,candidate_curve_index,"
           "candidate_segment_index,"
           "candidate_query_index,candidate_coordinate_index,"
           "candidate_discrete_index,candidate_attempt_index,domain_source,"
           "initial_source,has_primary_target,primary_target,"
           "auxiliary_coefficient_count,auxiliary_coefficients,"
           "has_auxiliary_target,auxiliary_target,"
           "coefficient_count,coefficients,initial_value,"
           "residual_tolerance,max_iterations,has_expected_domain,lower_bound,"
           "upper_bound,legacy_status,legacy_x,legacy_fx,"
           "newton_status,newton_iterations,newton_function_evaluations,"
           "newton_derivative_evaluations,newton_backtracks,newton_x,newton_fx,"
           "secant_endpoint_x0,secant_endpoint_x1,secant_endpoint_status,"
           "secant_endpoint_iterations,secant_endpoint_function_evaluations,"
           "secant_endpoint_x,secant_endpoint_fx,"
           "secant_local_x0,secant_local_x1,secant_local_status,"
           "secant_local_iterations,secant_local_function_evaluations,"
           "secant_local_x,secant_local_fx,"
           "hybrid_used_newton_fallback,hybrid_primary_status,"
           "hybrid_fallback_status,hybrid_final_method,hybrid_final_status,"
           "hybrid_iterations,hybrid_function_evaluations,"
           "hybrid_derivative_evaluations,hybrid_backtracks,"
           "hybrid_x,hybrid_fx\n";
  }

  void writeCoefficients(const std::vector<long double> &coefficients) {
    output_ << '"';
    for (std::size_t i = 0; i < coefficients.size(); ++i) {
      if (i != 0) output_ << ';';
      output_ << coefficients[i];
    }
    output_ << '"';
  }

  void record(const ScalarRootAuditRecord &record) {
    const std::size_t index = count_.fetch_add(1, std::memory_order_relaxed);
    if (index >= maxRecords_) return;

    ScalarRootOptions options;
    options.residualTolerance = record.residualTolerance;
    options.maxIterations = record.maxIterations;
    options.maxBacktracks = static_cast<int>(newtonSubCount());
    options.enforceDomain = record.hasExpectedDomain;
    options.lowerBound = record.lowerBound;
    options.upperBound = record.upperBound;

    const auto function = [&record](Real x) {
      return evaluate(record.coefficients, x);
    };
    const auto derivative = [&record](Real x) {
      return evaluateDerivative(record.coefficients, x);
    };

    const auto newton = backtrackingNewtonResult(function, derivative,
                                                 record.initialValue, options);

    Real endpointX0 = record.lowerBound;
    Real endpointX1 = record.upperBound;
    if (!record.hasExpectedDomain) {
      endpointX0 = record.initialValue - 1;
      endpointX1 = record.initialValue + 1;
    }
    const auto endpointSecant =
        secantResult(function, endpointX0, endpointX1, options);

    const Real domainWidth = endpointX1 - endpointX0;
    Real localX0 = std::max(endpointX0, record.initialValue - domainWidth / 4);
    Real localX1 = std::min(endpointX1, record.initialValue + domainWidth / 4);
    if (localX0 == localX1) {
      localX0 = endpointX0;
      localX1 = endpointX1;
    }
    const auto localSecant = secantResult(function, localX0, localX1, options);

    ScalarRootOptions fallbackNewtonOptions = options;
    fallbackNewtonOptions.enforceDomain = false;
    const auto hybrid = secantNewtonFallbackResult(
        function, derivative, endpointX0, endpointX1, record.initialValue,
        options, fallbackNewtonOptions);
    const auto &hybridFinal = hybrid.finalResult();

    std::lock_guard<std::mutex> lock(outputMutex_);
    output_ << std::setprecision(std::numeric_limits<long double>::max_digits10)
            << index + 1 << ',' << scalarRootCallSiteName(record.callSite)
            << ',' << record.metadata.candidateId << ','
            << record.metadata.curveIndex << ',' << record.metadata.segmentIndex
            << ',' << record.metadata.queryIndex << ','
            << record.metadata.coordinateIndex << ','
            << record.metadata.discreteIndex << ','
            << record.metadata.attemptIndex << ','
            << scalarRootAuditDomainSourceName(record.metadata.domainSource)
            << ','
            << scalarRootAuditInitialSourceName(record.metadata.initialSource)
            << ',' << record.metadata.hasPrimaryTarget << ','
            << record.metadata.primaryTarget << ','
            << record.metadata.auxiliaryCoefficients.size() << ',';
    writeCoefficients(record.metadata.auxiliaryCoefficients);
    output_ << ',' << record.metadata.hasAuxiliaryTarget << ','
            << record.metadata.auxiliaryTarget << ',' << record.coefficientCount
            << ',';
    writeCoefficients(record.coefficients);
    output_ << ',' << record.initialValue << ',' << record.residualTolerance
            << ',' << record.maxIterations << ',' << record.hasExpectedDomain
            << ',' << record.lowerBound << ',' << record.upperBound << ','
            << scalarRootLegacyStatusName(record.legacyStatus) << ','
            << record.legacyX << ',' << record.legacyFx << ','
            << scalarRootStatusName(newton.status) << ',' << newton.iterations
            << ',' << newton.functionEvaluations << ','
            << newton.derivativeEvaluations << ',' << newton.backtracks << ','
            << newton.x << ',' << newton.fx << ',' << endpointX0 << ','
            << endpointX1 << ',' << scalarRootStatusName(endpointSecant.status)
            << ',' << endpointSecant.iterations << ','
            << endpointSecant.functionEvaluations << ',' << endpointSecant.x
            << ',' << endpointSecant.fx << ',' << localX0 << ',' << localX1
            << ',' << scalarRootStatusName(localSecant.status) << ','
            << localSecant.iterations << ',' << localSecant.functionEvaluations
            << ',' << localSecant.x << ',' << localSecant.fx << ','
            << hybrid.usedNewtonFallback << ','
            << scalarRootStatusName(hybrid.secant.status) << ','
            << (hybrid.usedNewtonFallback
                    ? scalarRootStatusName(hybrid.newton.status)
                    : "not_run")
            << ',' << scalarRootMethodName(hybridFinal.method) << ','
            << scalarRootStatusName(hybridFinal.status) << ','
            << hybrid.iterations() << ',' << hybrid.functionEvaluations() << ','
            << hybrid.derivativeEvaluations() << ',' << hybrid.backtracks()
            << ',' << hybridFinal.x << ',' << hybridFinal.fx << '\n';
    if ((index + 1) % 1000 == 0) output_.flush();
  }

  std::ofstream output_;
  std::mutex outputMutex_;
  std::atomic<std::size_t> count_{0};
  std::size_t maxRecords_ = defaultMaxRecords_;
};

inline RootAuditRecorder rootAuditRecorder;
