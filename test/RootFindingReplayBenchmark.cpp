#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include "Core/Polynomial.h"

namespace {

struct ReplayCase {
  Polynomial<4, long double> polynomial;
  Real initialValue = 0;
  Real tolerance = 0;
  int maxIterations = 0;
  ScalarRootCallSite callSite = ScalarRootCallSite::Unspecified;
  Real lowerBound = 0;
  Real upperBound = 0;
};

std::vector<std::string> parseCsvLine(const std::string &line) {
  std::vector<std::string> fields;
  std::string field;
  bool quoted = false;
  for (std::size_t i = 0; i < line.size(); ++i) {
    const char ch = line[i];
    if (ch == '"') {
      if (quoted && i + 1 < line.size() && line[i + 1] == '"') {
        field.push_back('"');
        ++i;
      } else {
        quoted = !quoted;
      }
    } else if (ch == ',' && !quoted) {
      fields.push_back(field);
      field.clear();
    } else {
      field.push_back(ch);
    }
  }
  fields.push_back(field);
  return fields;
}

ScalarRootCallSite parseCallSite(const std::string &name) {
  if (name == "grid_line_spline") return ScalarRootCallSite::GridLineSpline;
  if (name == "point_location") return ScalarRootCallSite::PointLocation;
  return ScalarRootCallSite::Unspecified;
}

Polynomial<4, long double> parsePolynomial(const std::string &field) {
  Polynomial<4, long double> polynomial;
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

std::size_t columnIndex(const std::vector<std::string> &header,
                        const std::string &name) {
  const auto it = std::find(header.begin(), header.end(), name);
  if (it == header.end())
    throw std::runtime_error("audit CSV has no column: " + name);
  return static_cast<std::size_t>(it - header.begin());
}

std::vector<ReplayCase> loadCases(const std::string &path) {
  std::ifstream input(path);
  if (!input) throw std::runtime_error("cannot open audit CSV: " + path);

  std::string line;
  std::getline(input, line);
  const auto header = parseCsvLine(line);
  const std::size_t callSiteColumn = columnIndex(header, "call_site");
  const std::size_t countColumn = columnIndex(header, "coefficient_count");
  const std::size_t coefficientsColumn = columnIndex(header, "coefficients");
  const std::size_t initialColumn = columnIndex(header, "initial_value");
  const std::size_t toleranceColumn = columnIndex(header, "residual_tolerance");
  const std::size_t iterationsColumn = columnIndex(header, "max_iterations");
  const std::size_t lowerColumn = columnIndex(header, "lower_bound");
  const std::size_t upperColumn = columnIndex(header, "upper_bound");

  std::vector<ReplayCase> cases;
  while (std::getline(input, line)) {
    const auto fields = parseCsvLine(line);
    if (fields.size() != header.size() || fields[countColumn] != "4") continue;
    const auto callSite = parseCallSite(fields[callSiteColumn]);
    if (!scalarRootCallSiteSupportsHybrid(callSite)) continue;
    cases.push_back(ReplayCase{
        parsePolynomial(fields[coefficientsColumn]),
        std::stod(fields[initialColumn]), std::stod(fields[toleranceColumn]),
        std::stoi(fields[iterationsColumn]), callSite,
        std::stod(fields[lowerColumn]), std::stod(fields[upperColumn])});
  }
  if (cases.empty())
    throw std::runtime_error("audit CSV contains no supported replay cases");
  return cases;
}

double median(std::vector<double> values) {
  std::sort(values.begin(), values.end());
  return values[values.size() / 2];
}

double measure(const std::vector<ReplayCase> &cases,
               ScalarRootStrategy strategy, std::size_t rounds,
               long double &sink) {
  setScalarRootStrategy(strategy);
  long double sum = 0;
  const auto start = std::chrono::steady_clock::now();
  for (std::size_t round = 0; round < rounds; ++round) {
    for (const auto &item : cases) {
      sum += configuredRoot(item.polynomial, item.initialValue, item.tolerance,
                            item.maxIterations, item.callSite, item.lowerBound,
                            item.upperBound);
    }
  }
  const auto end = std::chrono::steady_clock::now();
  sink += sum;
  const double calls = static_cast<double>(rounds) * cases.size();
  return std::chrono::duration<double, std::nano>(end - start).count() / calls;
}

}  // namespace

int main(int argc, char **argv) try {
  if (argc < 2) {
    std::cerr << "usage: RootFindingReplayBenchmark AUDIT.csv [repeats] "
                 "[target_calls_per_repeat]\n";
    return 2;
  }

  const auto cases = loadCases(argv[1]);
  int repeats = argc > 2 ? std::atoi(argv[2]) : 9;
  std::size_t targetCalls =
      argc > 3 ? std::strtoull(argv[3], nullptr, 10) : 20000000;
  repeats = std::max(1, repeats | 1);
  const std::size_t rounds =
      std::max<std::size_t>(1, targetCalls / cases.size());

  std::vector<Real> legacyRoots;
  legacyRoots.reserve(cases.size());
  long double maximumLegacyResidual = 0;
  std::size_t legacyResidualViolations = 0;
  setScalarRootStrategy(ScalarRootStrategy::LegacyNewton);
  for (const auto &item : cases) {
    const Real legacyRoot = configuredRoot(
        item.polynomial, item.initialValue, item.tolerance, item.maxIterations,
        item.callSite, item.lowerBound, item.upperBound);
    legacyRoots.push_back(legacyRoot);
    const long double residual = std::abs(item.polynomial(legacyRoot));
    maximumLegacyResidual = std::max(maximumLegacyResidual, residual);
    legacyResidualViolations += residual > item.tolerance;
  }

  Real maximumRootDifference = 0;
  long double maximumHybridResidual = 0;
  std::size_t hybridResidualViolations = 0;
  setScalarRootStrategy(ScalarRootStrategy::EndpointSecantNewtonFallback);
  for (std::size_t i = 0; i < cases.size(); ++i) {
    const auto &item = cases[i];
    const Real hybridRoot = configuredRoot(
        item.polynomial, item.initialValue, item.tolerance, item.maxIterations,
        item.callSite, item.lowerBound, item.upperBound);
    maximumRootDifference =
        std::max(maximumRootDifference, std::abs(hybridRoot - legacyRoots[i]));
    const long double residual = std::abs(item.polynomial(hybridRoot));
    maximumHybridResidual = std::max(maximumHybridResidual, residual);
    hybridResidualViolations += residual > item.tolerance;
  }

  long double sink = 0;
  std::vector<double> legacyTimes;
  std::vector<double> hybridTimes;
  legacyTimes.reserve(repeats);
  hybridTimes.reserve(repeats);
  for (int repeat = 0; repeat < repeats; ++repeat) {
    if (repeat % 2 == 0) {
      legacyTimes.push_back(
          measure(cases, ScalarRootStrategy::LegacyNewton, rounds, sink));
      hybridTimes.push_back(
          measure(cases, ScalarRootStrategy::EndpointSecantNewtonFallback,
                  rounds, sink));
    } else {
      hybridTimes.push_back(
          measure(cases, ScalarRootStrategy::EndpointSecantNewtonFallback,
                  rounds, sink));
      legacyTimes.push_back(
          measure(cases, ScalarRootStrategy::LegacyNewton, rounds, sink));
    }
  }

  const double legacyMedian = median(legacyTimes);
  const double hybridMedian = median(hybridTimes);
  std::cout << std::setprecision(10);
  std::cout << "replay_cases=" << cases.size() << '\n';
  std::cout << "rounds_per_repeat=" << rounds << '\n';
  std::cout << "repeats=" << repeats << '\n';
  std::cout << "maximum_root_difference=" << maximumRootDifference << '\n';
  std::cout << "maximum_legacy_residual=" << maximumLegacyResidual << '\n';
  std::cout << "maximum_hybrid_residual=" << maximumHybridResidual << '\n';
  std::cout << "legacy_residual_violations=" << legacyResidualViolations
            << '\n';
  std::cout << "hybrid_residual_violations=" << hybridResidualViolations
            << '\n';
  std::cout << "legacy_ns_per_call_median=" << legacyMedian << '\n';
  std::cout << "hybrid_ns_per_call_median=" << hybridMedian << '\n';
  std::cout << "hybrid_to_legacy_ratio=" << hybridMedian / legacyMedian << '\n';
  std::cout << "hybrid_change_percent="
            << (hybridMedian / legacyMedian - 1) * 100 << '\n';
  std::cout << "sink=" << sink << '\n';
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
