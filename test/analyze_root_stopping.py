#!/usr/bin/env python3

import argparse
import csv
import math
from collections import defaultdict
from dataclasses import dataclass, field
from decimal import Decimal, localcontext
from pathlib import Path


ALGORITHMS = (
    ("legacy", "legacy_status", "returned", "legacy_x"),
    ("newton", "newton_status", "converged", "newton_x"),
    ("endpoint_secant", "secant_endpoint_status", "converged",
     "secant_endpoint_x"),
    ("local_secant", "secant_local_status", "converged", "secant_local_x"),
    ("hybrid", "hybrid_final_status", "converged", "hybrid_x"),
)


def parse_arguments():
    parser = argparse.ArgumentParser(
        description=(
            "Compare root-audit returns with a high-precision local reference."
        ))
    parser.add_argument("csv", nargs="+", type=Path)
    parser.add_argument("--precision", type=int, default=80)
    parser.add_argument(
        "--normalized-parameter-threshold", type=float, default=1e-8,
        help="reporting threshold relative to expected-domain width")
    parser.add_argument(
        "--expect-rows", type=int,
        help="fail if the input does not contain exactly this many rows")
    parser.add_argument(
        "--require-complete-reference", action="store_true",
        help="fail if any local high-precision refinement is unavailable")
    return parser.parse_args()


def binary64_decimal(text):
    return Decimal.from_float(float(text))


def recorded_coefficient_decimal(text):
    # The audited local polynomials use long-double coefficients and are
    # written with long-double max_digits10. Decimal preserves that recorded
    # value instead of silently rounding it through Python's binary64 float.
    return Decimal(text)


def parse_coefficients(row):
    return [recorded_coefficient_decimal(value)
            for value in row["coefficients"].split(";")]


def horner(coefficients, parameter):
    value = Decimal(0)
    for coefficient in reversed(coefficients):
        value = value * parameter + coefficient
    return value


def derivative_horner(coefficients, parameter):
    value = Decimal(0)
    for degree in range(len(coefficients) - 1, 0, -1):
        value = value * parameter + degree * coefficients[degree]
    return value


def absolute_term_sum(coefficients, parameter):
    absolute_parameter = abs(parameter)
    power = Decimal(1)
    total = Decimal(0)
    for coefficient in coefficients:
        total += abs(coefficient) * power
        power *= absolute_parameter
    return total


def horner_roundoff_bound(coefficients, parameter, significand_bits=64):
    degree = max(0, len(coefficients) - 1)
    operation_count = 2 * degree
    if operation_count == 0:
        return Decimal(0)
    unit_roundoff = Decimal(2) ** (-significand_bits)
    gamma = (operation_count * unit_roundoff /
             (Decimal(1) - operation_count * unit_roundoff))
    return gamma * absolute_term_sum(coefficients, parameter)


@dataclass
class ReferenceRoot:
    parameter: Decimal
    residual: Decimal
    derivative: Decimal
    iterations: int


def refine_reference(coefficients, initial_parameter, precision=80,
                     max_iterations=50):
    with localcontext() as context:
        context.prec = precision
        parameter = initial_parameter
        iterations = 0
        for iteration in range(1, max_iterations + 1):
            residual = horner(coefficients, parameter)
            derivative = derivative_horner(coefficients, parameter)
            if derivative == 0:
                raise ArithmeticError("zero derivative in reference refinement")
            next_parameter = parameter - residual / derivative
            iterations = iteration
            if next_parameter == parameter:
                break
            parameter = next_parameter

        residual = abs(horner(coefficients, parameter))
        derivative = derivative_horner(coefficients, parameter)
        scale = absolute_term_sum(coefficients, parameter)
        reference_limit = Decimal(10) ** (-(precision // 2))
        if residual > reference_limit * max(scale, Decimal(1)):
            raise ArithmeticError(
                f"reference residual too large: {residual}")
        return ReferenceRoot(+parameter, +residual, +derivative, iterations)


def quantile(values, probability):
    if not values:
        return math.nan
    ordered = sorted(values)
    position = (len(ordered) - 1) * probability
    lower = math.floor(position)
    upper = math.ceil(position)
    if lower == upper:
        return ordered[lower]
    fraction = position - lower
    if isinstance(ordered[lower], Decimal):
        fraction = Decimal(str(fraction))
    return ordered[lower] + (ordered[upper] - ordered[lower]) * fraction


@dataclass
class AlgorithmMetrics:
    compared: int = 0
    exact_residual_violations: int = 0
    within_recorded_horner_bound: int = 0
    within_parameter_floor_model: int = 0
    normalized_parameter_over_threshold: int = 0
    normalized_parameter_differences: list = field(default_factory=list)
    ulp_differences: list = field(default_factory=list)
    normalized_residuals: list = field(default_factory=list)

    def add(self, coefficients, reference, returned, requested_tolerance,
            domain_width, normalized_parameter_threshold):
        exact_residual = abs(horner(coefficients, returned))
        value_scale = absolute_term_sum(coefficients, returned)
        roundoff_bound = horner_roundoff_bound(coefficients, returned)
        parameter_difference = abs(returned - reference.parameter)
        normalized_parameter = parameter_difference / domain_width
        ulp = Decimal.from_float(math.ulp(float(returned)))

        self.compared += 1
        self.exact_residual_violations += (
            exact_residual > requested_tolerance)
        self.within_recorded_horner_bound += exact_residual <= roundoff_bound
        if reference.derivative != 0:
            parameter_floor = roundoff_bound / abs(reference.derivative)
            self.within_parameter_floor_model += (
                parameter_difference <= parameter_floor)
        self.normalized_parameter_over_threshold += (
            normalized_parameter > normalized_parameter_threshold)
        self.normalized_parameter_differences.append(float(normalized_parameter))
        # Retain Decimal here: roots near zero can be more than 1e308 binary64
        # ULPs from the local reference, which would overflow a Python float.
        self.ulp_differences.append(parameter_difference / ulp)
        if value_scale != 0:
            self.normalized_residuals.append(float(exact_residual / value_scale))


def available_algorithms(fieldnames):
    return [specification for specification in ALGORITHMS
            if specification[1] in fieldnames and
            specification[3] in fieldnames]


def _analyze(paths, precision, normalized_parameter_threshold):
    threshold = Decimal.from_float(normalized_parameter_threshold)
    metrics = defaultdict(AlgorithmMetrics)
    call_counts = defaultdict(int)
    reference_failures = 0
    reference_outside_domain = 0
    reference_outside_by_call_site = defaultdict(int)
    reference_outside_normalized_excesses = []
    total_rows = 0
    algorithm_specifications = None

    for path in paths:
        with path.open(newline="") as stream:
            reader = csv.DictReader(stream)
            if reader.fieldnames is None:
                raise ValueError(f"{path}: CSV has no header")
            current_algorithms = available_algorithms(reader.fieldnames)
            if algorithm_specifications is None:
                algorithm_specifications = current_algorithms
            elif current_algorithms != algorithm_specifications:
                raise ValueError(f"{path}: inconsistent algorithm columns")

            for row in reader:
                total_rows += 1
                call_site = row["call_site"]
                call_counts[call_site] += 1
                coefficients = parse_coefficients(row)
                legacy_parameter = binary64_decimal(row["legacy_x"])
                lower = binary64_decimal(row["lower_bound"])
                upper = binary64_decimal(row["upper_bound"])
                domain_width = upper - lower
                if domain_width <= 0:
                    raise ValueError(f"{path}: nonpositive expected domain")
                requested_tolerance = binary64_decimal(
                    row["residual_tolerance"])
                try:
                    reference = refine_reference(
                        coefficients, legacy_parameter, precision)
                except ArithmeticError:
                    reference_failures += 1
                    continue
                if not lower <= reference.parameter <= upper:
                    reference_outside_domain += 1
                    reference_outside_by_call_site[call_site] += 1
                    excess = (lower - reference.parameter
                              if reference.parameter < lower
                              else reference.parameter - upper)
                    reference_outside_normalized_excesses.append(
                        float(excess / domain_width))

                for algorithm, status_column, success_status, x_column in (
                        algorithm_specifications):
                    if row[status_column] != success_status:
                        continue
                    returned = binary64_decimal(row[x_column])
                    for group in ("all", call_site):
                        metrics[(group, algorithm)].add(
                            coefficients, reference, returned,
                            requested_tolerance, domain_width, threshold)

    return {
        "total_rows": total_rows,
        "call_counts": dict(call_counts),
        "reference_failures": reference_failures,
        "reference_outside_domain": reference_outside_domain,
        "reference_outside_by_call_site": dict(
            reference_outside_by_call_site),
        "reference_outside_normalized_excesses": (
            reference_outside_normalized_excesses),
        "algorithms": [item[0] for item in algorithm_specifications or []],
        "metrics": metrics,
        "normalized_parameter_threshold": normalized_parameter_threshold,
    }


def analyze(paths, precision=80, normalized_parameter_threshold=1e-8):
    with localcontext() as context:
        context.prec = precision
        return _analyze(paths, precision, normalized_parameter_threshold)


def print_report(result):
    print(f"rows={result['total_rows']}")
    print(f"reference_failures={result['reference_failures']}")
    print(f"reference_outside_domain={result['reference_outside_domain']}")
    if result["reference_outside_domain"]:
        print("reference_outside_by_call_site=" + ",".join(
            f"{name}:{count}" for name, count in
            sorted(result["reference_outside_by_call_site"].items())))
        print("reference_outside_normalized_excess_max=" +
              f"{max(result['reference_outside_normalized_excesses']):.6g}")
    print("call_counts=" + ",".join(
        f"{name}:{count}" for name, count in
        sorted(result["call_counts"].items())))
    print()
    print("The normalized parameter threshold is a reporting value, not a "
          "production geometry tolerance.")
    print("The local reference refines the legacy-returned root for the "
          "recorded long-double-coefficient polynomial; it is not a global root or "
          "geometry certificate.")
    print("The Horner bound is a standard 64-significand-bit evaluation model. ULP "
          "counts can be extremely large when a recorded return is zero.")
    print()
    print("| group | algorithm | compared | exact residual > request | "
          "within recorded Horner model | within parameter-floor model | "
          "parameter > threshold | parameter/domain p99 | maximum | "
          "ULP p99 | maximum | normalized residual maximum |")
    print("|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
    groups = ["all"] + sorted(result["call_counts"])
    for group in groups:
        for algorithm in result["algorithms"]:
            item = result["metrics"].get((group, algorithm))
            if item is None or item.compared == 0:
                continue
            print(
                f"| {group} | {algorithm} | {item.compared} | "
                f"{item.exact_residual_violations} | "
                f"{item.within_recorded_horner_bound} | "
                f"{item.within_parameter_floor_model} | "
                f"{item.normalized_parameter_over_threshold} | "
                f"{quantile(item.normalized_parameter_differences, 0.99):.6g} | "
                f"{max(item.normalized_parameter_differences):.6g} | "
                f"{quantile(item.ulp_differences, 0.99):.6g} | "
                f"{max(item.ulp_differences):.6g} | "
                f"{max(item.normalized_residuals, default=math.nan):.6g} |")


def main():
    arguments = parse_arguments()
    if arguments.precision < 40:
        raise ValueError("precision must be at least 40 decimal digits")
    result = analyze(arguments.csv, arguments.precision,
                     arguments.normalized_parameter_threshold)
    if result["total_rows"] == 0:
        raise ValueError("no audit rows found")
    if (arguments.expect_rows is not None and
            result["total_rows"] != arguments.expect_rows):
        raise ValueError(
            f"expected {arguments.expect_rows} rows, found "
            f"{result['total_rows']}")
    print_report(result)
    if arguments.require_complete_reference and result["reference_failures"]:
        raise ArithmeticError(
            f"{result['reference_failures']} reference refinements failed")


if __name__ == "__main__":
    main()
