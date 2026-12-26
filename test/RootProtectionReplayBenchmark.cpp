#include <gsl/gsl_errno.h>
#include <gsl/gsl_roots.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

#include "Core/Polynomial.h"

namespace {

using ReplayPolynomial = Polynomial<4, long double>;

struct ReplayCase {
  ReplayPolynomial polynomial;
  Real tolerance = 0;
  int maxIterations = 0;
  Real lowerBound = 0;
  Real upperBound = 0;
  Real legacyRoot = std::numeric_limits<Real>::quiet_NaN();
};

std::vector<std::string> parseCsvLine(const std::string& line) {
  std::vector<std::string> fields;
  std::string field;
  bool quoted = false;
  for (std::size_t index = 0; index < line.size(); ++index) {
    const char character = line[index];
    if (character == '"') {
      if (quoted && index + 1 < line.size() && line[index + 1] == '"') {
        field.push_back('"');
        ++index;
      } else {
        quoted = !quoted;
      }
    } else if (character == ',' && !quoted) {
      fields.push_back(field);
      field.clear();
    } else {
      field.push_back(character);
    }
  }
  fields.push_back(field);
  return fields;
}

ReplayPolynomial parsePolynomial(const std::string& field) {
  ReplayPolynomial polynomial;
  std::size_t begin = 0;
  for (int coefficient = 0; coefficient < 4; ++coefficient) {
    const std::size_t end = field.find(';', begin);
    const std::string value = field.substr(begin, end - begin);
    if (value.empty()) throw std::runtime_error("empty coefficient in CSV");
    polynomial[coefficient] = std::stold(value);
    if (coefficient < 3 && end == std::string::npos)
      throw std::runtime_error("expected four polynomial coefficients");
    begin = end + 1;
  }
  return polynomial;
}

bool supportedCallSite(const std::string& name) {
  return name == "grid_line_spline" || name == "point_location";
}

std::size_t columnIndex(const std::vector<std::string>& header,
                        const std::string& name) {
  const auto it = std::find(header.begin(), header.end(), name);
  if (it == header.end())
    throw std::runtime_error("audit CSV has no column: " + name);
  return static_cast<std::size_t>(it - header.begin());
}

std::vector<ReplayCase> loadCases(const std::string& path) {
  std::ifstream input(path);
  if (!input) throw std::runtime_error("cannot open audit CSV: " + path);

  std::string line;
  std::getline(input, line);
  const auto header = parseCsvLine(line);
  const std::size_t callSiteColumn = columnIndex(header, "call_site");
  const std::size_t countColumn = columnIndex(header, "coefficient_count");
  const std::size_t coefficientsColumn = columnIndex(header, "coefficients");
  const std::size_t toleranceColumn = columnIndex(header, "residual_tolerance");
  const std::size_t iterationsColumn = columnIndex(header, "max_iterations");
  const std::size_t lowerColumn = columnIndex(header, "lower_bound");
  const std::size_t upperColumn = columnIndex(header, "upper_bound");
  const std::size_t legacyColumn = columnIndex(header, "legacy_x");

  std::vector<ReplayCase> cases;
  while (std::getline(input, line)) {
    const auto fields = parseCsvLine(line);
    if (fields.size() != header.size() || fields[countColumn] != "4" ||
        !supportedCallSite(fields[callSiteColumn]))
      continue;
    cases.push_back(ReplayCase{
        parsePolynomial(fields[coefficientsColumn]),
        std::stod(fields[toleranceColumn]),
        std::stoi(fields[iterationsColumn]), std::stod(fields[lowerColumn]),
        std::stod(fields[upperColumn]), std::stod(fields[legacyColumn])});
  }
  if (cases.empty())
    throw std::runtime_error("audit CSV contains no supported replay cases");
  return cases;
}

enum class ProtectedStatus {
  Converged,
  InvalidBracket,
  NonFiniteValue,
  Stagnated,
  MaxIterations
};

struct ProtectedResult {
  ProtectedStatus status = ProtectedStatus::MaxIterations;
  Real x = std::numeric_limits<Real>::quiet_NaN();
  Real fx = std::numeric_limits<Real>::quiet_NaN();
  int iterations = 0;
  int functionEvaluations = 0;
};

ProtectedResult protectedSecantBisection(const ReplayPolynomial& polynomial,
                                         Real lower, Real upper,
                                         Real residualTolerance,
                                         int maxIterations,
                                         Real guardFraction = 0.1) {
  ProtectedResult result;
  Real lowerValue = polynomial(lower);
  Real upperValue = polynomial(upper);
  result.functionEvaluations = 2;
  if (!std::isfinite(lowerValue) || !std::isfinite(upperValue)) {
    result.status = ProtectedStatus::NonFiniteValue;
    return result;
  }
  if (std::abs(lowerValue) <= residualTolerance) {
    result.status = ProtectedStatus::Converged;
    result.x = lower;
    result.fx = lowerValue;
    return result;
  }
  if (std::abs(upperValue) <= residualTolerance) {
    result.status = ProtectedStatus::Converged;
    result.x = upper;
    result.fx = upperValue;
    return result;
  }
  if (std::signbit(lowerValue) == std::signbit(upperValue)) {
    result.status = ProtectedStatus::InvalidBracket;
    return result;
  }

  for (int iteration = 1; iteration <= maxIterations; ++iteration) {
    const Real width = upper - lower;
    const Real denominator = upperValue - lowerValue;
    Real candidate = upper - upperValue * width / denominator;
    const Real guardedLower = lower + guardFraction * width;
    const Real guardedUpper = upper - guardFraction * width;
    if (!std::isfinite(candidate) || candidate <= guardedLower ||
        candidate >= guardedUpper)
      candidate = lower + width / 2;
    if (!(candidate > lower && candidate < upper)) {
      result.status = ProtectedStatus::Stagnated;
      return result;
    }

    const Real candidateValue = polynomial(candidate);
    ++result.functionEvaluations;
    result.x = candidate;
    result.fx = candidateValue;
    result.iterations = iteration;
    if (!std::isfinite(candidateValue)) {
      result.status = ProtectedStatus::NonFiniteValue;
      return result;
    }
    if (std::abs(candidateValue) <= residualTolerance) {
      result.status = ProtectedStatus::Converged;
      return result;
    }
    if (std::signbit(lowerValue) != std::signbit(candidateValue)) {
      upper = candidate;
      upperValue = candidateValue;
    } else {
      lower = candidate;
      lowerValue = candidateValue;
    }
  }
  return result;
}

struct GslResult {
  bool converged = false;
  int status = GSL_CONTINUE;
  Real x = std::numeric_limits<Real>::quiet_NaN();
  Real fx = std::numeric_limits<Real>::quiet_NaN();
  int iterations = 0;
  int callbackEvaluations = 0;
  int residualEvaluations = 0;
  bool evaluatedOutsideDomain = false;
};

struct GslContext {
  const ReplayPolynomial* polynomial = nullptr;
  GslResult* result = nullptr;
  Real lower = 0;
  Real upper = 0;

  static double evaluate(double parameter, void* rawContext) {
    auto* context = static_cast<GslContext*>(rawContext);
    ++context->result->callbackEvaluations;
    context->result->evaluatedOutsideDomain |=
        parameter < context->lower || parameter > context->upper;
    return (*context->polynomial)(parameter);
  }
};

class GslBrentRunner {
 public:
  GslBrentRunner() : solver_(gsl_root_fsolver_alloc(gsl_root_fsolver_brent)) {
    if (solver_ == nullptr)
      throw std::runtime_error("cannot allocate GSL Brent");
  }

  ~GslBrentRunner() { gsl_root_fsolver_free(solver_); }

  GslBrentRunner(const GslBrentRunner&) = delete;
  GslBrentRunner& operator=(const GslBrentRunner&) = delete;

  const char* name() const { return gsl_root_fsolver_name(solver_); }

  GslResult solve(const ReplayCase& item) {
    GslResult result;
    GslContext context{&item.polynomial, &result, item.lowerBound,
                       item.upperBound};
    gsl_function function;
    function.function = &GslContext::evaluate;
    function.params = &context;

    result.status = gsl_root_fsolver_set(solver_, &function, item.lowerBound,
                                         item.upperBound);
    if (result.status != GSL_SUCCESS) return result;
    for (int iteration = 1; iteration <= item.maxIterations; ++iteration) {
      result.status = gsl_root_fsolver_iterate(solver_);
      if (result.status != GSL_SUCCESS) return result;
      result.iterations = iteration;
      result.x = gsl_root_fsolver_root(solver_);
      result.evaluatedOutsideDomain |=
          result.x < item.lowerBound || result.x > item.upperBound;
      result.fx = item.polynomial(result.x);
      ++result.residualEvaluations;
      if (!std::isfinite(result.fx)) {
        result.status = GSL_EBADFUNC;
        return result;
      }
      if (std::abs(result.fx) <= item.tolerance) {
        result.status = GSL_SUCCESS;
        result.converged = true;
        return result;
      }
      result.status = GSL_CONTINUE;
    }
    return result;
  }

 private:
  gsl_root_fsolver* solver_;
};

struct Summary {
  std::size_t converged = 0;
  std::size_t residualViolations = 0;
  std::size_t outsideDomain = 0;
  std::size_t otherFailures = 0;
  long long functionEvaluations = 0;
  long long residualEvaluations = 0;
  long double maximumResidual = 0;
  std::vector<Real> legacyDifferences;
};

void addConverged(Summary& summary, const ReplayCase& item, Real x, Real fx,
                  int functionEvaluations, int residualEvaluations = 0) {
  ++summary.converged;
  summary.functionEvaluations += functionEvaluations;
  summary.residualEvaluations += residualEvaluations;
  const long double residual = std::abs(static_cast<long double>(fx));
  summary.maximumResidual = std::max(summary.maximumResidual, residual);
  summary.residualViolations += residual > item.tolerance;
  summary.legacyDifferences.push_back(std::abs(x - item.legacyRoot));
}

double percentile(std::vector<Real> values, double probability) {
  if (values.empty()) return std::numeric_limits<double>::quiet_NaN();
  std::sort(values.begin(), values.end());
  const auto index = static_cast<std::size_t>(
      std::ceil(probability * static_cast<double>(values.size())) - 1);
  return values[std::min(index, values.size() - 1)];
}

double median(std::vector<double> values) {
  std::sort(values.begin(), values.end());
  return values[values.size() / 2];
}

enum class TimedMethod { RawSecant, ProtectedSecant, GslBrent };

double measure(const std::vector<ReplayCase>& cases, TimedMethod method,
               std::size_t rounds, long double& sink) {
  GslBrentRunner gslRunner;
  long double sum = 0;
  const auto start = std::chrono::steady_clock::now();
  for (std::size_t round = 0; round < rounds; ++round) {
    for (const auto& item : cases) {
      if (method == TimedMethod::RawSecant) {
        ScalarRootOptions options;
        options.residualTolerance = item.tolerance;
        options.maxIterations = item.maxIterations;
        options.enforceDomain = true;
        options.lowerBound = item.lowerBound;
        options.upperBound = item.upperBound;
        const auto result = secantRootResult(item.polynomial, item.lowerBound,
                                             item.upperBound, options);
        if (std::isfinite(result.x)) sum += result.x;
      } else if (method == TimedMethod::ProtectedSecant) {
        const auto result = protectedSecantBisection(
            item.polynomial, item.lowerBound, item.upperBound, item.tolerance,
            item.maxIterations);
        if (std::isfinite(result.x)) sum += result.x;
      } else {
        const auto result = gslRunner.solve(item);
        if (std::isfinite(result.x)) sum += result.x;
      }
    }
  }
  const auto end = std::chrono::steady_clock::now();
  sink += sum;
  const double calls = static_cast<double>(rounds) * cases.size();
  return std::chrono::duration<double, std::nano>(end - start).count() / calls;
}

void printSummary(const std::string& name, const Summary& summary,
                  std::size_t caseCount) {
  std::cout << name << "_converged=" << summary.converged << '\n';
  std::cout << name << "_outside_domain=" << summary.outsideDomain << '\n';
  std::cout << name << "_other_failures=" << summary.otherFailures << '\n';
  std::cout << name << "_residual_violations=" << summary.residualViolations
            << '\n';
  std::cout << name << "_maximum_residual=" << summary.maximumResidual << '\n';
  std::cout << name << "_mean_function_evaluations="
            << static_cast<double>(summary.functionEvaluations) / caseCount
            << '\n';
  if (summary.residualEvaluations != 0) {
    std::cout << name << "_mean_wrapper_residual_evaluations="
              << static_cast<double>(summary.residualEvaluations) / caseCount
              << '\n';
    std::cout << name << "_mean_total_function_evaluations="
              << static_cast<double>(summary.functionEvaluations +
                                     summary.residualEvaluations) /
                     caseCount
              << '\n';
  }
  std::cout << name << "_p99_parameter_difference_from_legacy="
            << percentile(summary.legacyDifferences, 0.99) << '\n';
  std::cout << name << "_maximum_parameter_difference_from_legacy="
            << percentile(summary.legacyDifferences, 1.0) << '\n';
}

}  // namespace

int main(int argc, char** argv) try {
  if (argc < 2) {
    std::cerr << "usage: RootProtectionReplayBenchmark AUDIT.csv [repeats] "
                 "[target_calls_per_repeat]\n";
    return 2;
  }
  gsl_set_error_handler_off();
  const auto cases = loadCases(argv[1]);
  int repeats = argc > 2 ? std::atoi(argv[2]) : 7;
  const std::size_t targetCalls =
      argc > 3 ? std::strtoull(argv[3], nullptr, 10) : 1000000;
  repeats = std::max(1, repeats | 1);
  const std::size_t rounds =
      std::max<std::size_t>(1, targetCalls / cases.size());

  Summary rawSummary;
  Summary protectedSummary;
  Summary gslSummary;
  std::size_t endpointSignChanges = 0;
  GslBrentRunner gslRunner;
  for (const auto& item : cases) {
    const Real lowerValue = item.polynomial(item.lowerBound);
    const Real upperValue = item.polynomial(item.upperBound);
    endpointSignChanges += std::signbit(lowerValue) != std::signbit(upperValue);

    ScalarRootOptions options;
    options.residualTolerance = item.tolerance;
    options.maxIterations = item.maxIterations;
    options.enforceDomain = true;
    options.lowerBound = item.lowerBound;
    options.upperBound = item.upperBound;
    const auto raw = secantRootResult(item.polynomial, item.lowerBound,
                                      item.upperBound, options);
    if (raw.converged()) {
      addConverged(rawSummary, item, raw.x, raw.fx, raw.functionEvaluations);
    } else if (raw.status == ScalarRootStatus::OutsideDomain) {
      ++rawSummary.outsideDomain;
      rawSummary.functionEvaluations += raw.functionEvaluations;
    } else {
      ++rawSummary.otherFailures;
      rawSummary.functionEvaluations += raw.functionEvaluations;
    }

    const auto protectedResult = protectedSecantBisection(
        item.polynomial, item.lowerBound, item.upperBound, item.tolerance,
        item.maxIterations);
    if (protectedResult.status == ProtectedStatus::Converged) {
      addConverged(protectedSummary, item, protectedResult.x,
                   protectedResult.fx, protectedResult.functionEvaluations);
    } else {
      ++protectedSummary.otherFailures;
      protectedSummary.functionEvaluations +=
          protectedResult.functionEvaluations;
    }

    const auto gslResult = gslRunner.solve(item);
    if (gslResult.converged) {
      addConverged(gslSummary, item, gslResult.x, gslResult.fx,
                   gslResult.callbackEvaluations,
                   gslResult.residualEvaluations);
    } else {
      ++gslSummary.otherFailures;
      gslSummary.functionEvaluations += gslResult.callbackEvaluations;
      gslSummary.residualEvaluations += gslResult.residualEvaluations;
    }
    gslSummary.outsideDomain += gslResult.evaluatedOutsideDomain;
  }

  long double sink = 0;
  std::vector<double> rawTimes;
  std::vector<double> protectedTimes;
  std::vector<double> gslTimes;
  for (int repeat = 0; repeat < repeats; ++repeat) {
    const int first = repeat % 3;
    for (int offset = 0; offset < 3; ++offset) {
      const int selected = (first + offset) % 3;
      if (selected == 0)
        rawTimes.push_back(
            measure(cases, TimedMethod::RawSecant, rounds, sink));
      else if (selected == 1)
        protectedTimes.push_back(
            measure(cases, TimedMethod::ProtectedSecant, rounds, sink));
      else
        gslTimes.push_back(measure(cases, TimedMethod::GslBrent, rounds, sink));
    }
  }

  const double rawMedian = median(rawTimes);
  const double protectedMedian = median(protectedTimes);
  const double gslMedian = median(gslTimes);
  std::cout << std::setprecision(12);
  std::cout << "replay_cases=" << cases.size() << '\n';
  std::cout << "endpoint_sign_changes=" << endpointSignChanges << '\n';
  std::cout << "gsl_solver=" << gslRunner.name() << '\n';
  printSummary("raw_secant", rawSummary, cases.size());
  printSummary("protected_secant", protectedSummary, cases.size());
  printSummary("gsl_brent", gslSummary, cases.size());
  std::cout << "timing_rounds_per_repeat=" << rounds << '\n';
  std::cout << "timing_repeats=" << repeats << '\n';
  std::cout << "raw_secant_ns_per_call_median=" << rawMedian << '\n';
  std::cout << "protected_secant_ns_per_call_median=" << protectedMedian
            << '\n';
  std::cout << "gsl_brent_ns_per_call_median=" << gslMedian << '\n';
  std::cout << "protected_to_raw_time_ratio=" << protectedMedian / rawMedian
            << '\n';
  std::cout << "gsl_to_raw_time_ratio=" << gslMedian / rawMedian << '\n';
  std::cout << "sink=" << sink << '\n';

  const bool protectedComplete = protectedSummary.converged == cases.size() &&
                                 protectedSummary.residualViolations == 0;
  const bool gslComplete = gslSummary.converged == cases.size() &&
                           gslSummary.residualViolations == 0 &&
                           gslSummary.outsideDomain == 0;
  return endpointSignChanges == cases.size() && protectedComplete && gslComplete
             ? 0
             : 1;
} catch (const std::exception& error) {
  std::cerr << error.what() << '\n';
  return 1;
}
