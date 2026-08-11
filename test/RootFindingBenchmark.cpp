#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <vector>

#include "Core/Polynomial.h"

namespace {

template <int Order>
double measureEvaluation(const Polynomial<Order, Real> &polynomial,
                         const std::vector<Real> &parameters,
                         std::uint64_t iterations, Real &sink) {
  Real sums[4] = {0, 0, 0, 0};
  const std::size_t mask = parameters.size() - 1;
  const auto start = std::chrono::steady_clock::now();
  for (std::uint64_t i = 0; i < iterations; i += 4) {
    sums[0] += polynomial(parameters[(i + 0) & mask]);
    sums[1] += polynomial(parameters[(i + 1) & mask]);
    sums[2] += polynomial(parameters[(i + 2) & mask]);
    sums[3] += polynomial(parameters[(i + 3) & mask]);
  }
  const auto end = std::chrono::steady_clock::now();
  sink += sums[0] + sums[1] + sums[2] + sums[3];
  return std::chrono::duration<double, std::nano>(end - start).count() /
         static_cast<double>(iterations);
}

double median(std::vector<double> values) {
  std::sort(values.begin(), values.end());
  return values[values.size() / 2];
}

}  // namespace

int main(int argc, char **argv) {
  std::uint64_t iterations = 20000000;
  int repeats = 9;
  if (argc > 1) iterations = std::strtoull(argv[1], nullptr, 10);
  if (argc > 2) repeats = std::atoi(argv[2]);
  iterations = std::max<std::uint64_t>(4, iterations - iterations % 4);
  repeats = std::max(1, repeats | 1);

  Polynomial<4, Real> function{0.173, -1.271, 0.731, 2.137};
  const auto derivative = function.der();
  std::vector<Real> parameters(4096);
  for (std::size_t i = 0; i < parameters.size(); ++i) {
    parameters[i] = -0.75 + 1.5 * static_cast<Real>(i) /
                                static_cast<Real>(parameters.size() - 1);
  }

  Real sink = 0;
  std::vector<double> functionTimes;
  std::vector<double> derivativeTimes;
  functionTimes.reserve(repeats);
  derivativeTimes.reserve(repeats);
  for (int repeat = 0; repeat < repeats; ++repeat) {
    if (repeat % 2 == 0) {
      functionTimes.push_back(
          measureEvaluation(function, parameters, iterations, sink));
      derivativeTimes.push_back(
          measureEvaluation(derivative, parameters, iterations, sink));
    } else {
      derivativeTimes.push_back(
          measureEvaluation(derivative, parameters, iterations, sink));
      functionTimes.push_back(
          measureEvaluation(function, parameters, iterations, sink));
    }
  }

  const double functionMedian = median(functionTimes);
  const double derivativeMedian = median(derivativeTimes);
  std::cout << std::setprecision(10);
  std::cout << "iterations_per_repeat=" << iterations << '\n';
  std::cout << "repeats=" << repeats << '\n';
  std::cout << "function_ns_per_evaluation_median=" << functionMedian << '\n';
  std::cout << "derivative_ns_per_evaluation_median=" << derivativeMedian
            << '\n';
  std::cout << "derivative_to_function_ratio="
            << derivativeMedian / functionMedian << '\n';
  std::cout << "sink=" << sink << '\n';
  return 0;
}
