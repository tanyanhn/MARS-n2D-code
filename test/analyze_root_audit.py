#!/usr/bin/env python3

import argparse
import csv
import math
from collections import Counter
from pathlib import Path


ALGORITHMS = (
    ("newton", "newton_status", "newton_function_evaluations",
     "newton_derivative_evaluations", "newton_x"),
    ("endpoint_secant", "secant_endpoint_status",
     "secant_endpoint_function_evaluations", None, "secant_endpoint_x"),
    ("local_secant", "secant_local_status",
     "secant_local_function_evaluations", None, "secant_local_x"),
    ("endpoint_secant_newton_fallback", "hybrid_final_status",
     "hybrid_function_evaluations", "hybrid_derivative_evaluations",
     "hybrid_x"),
)


def parse_arguments():
    parser = argparse.ArgumentParser(
        description="Summarize MARS_ROOT_AUDIT_CSV output.")
    parser.add_argument("csv", nargs="+", type=Path,
                        help="one or more root-audit CSV files")
    parser.add_argument(
        "--derivative-cost-ratio", type=float, default=0.807,
        help="derivative/function evaluation cost ratio (default: 0.807)")
    return parser.parse_args()


def load_rows(paths):
    rows = []
    for path in paths:
        with path.open(newline="") as stream:
            reader = csv.DictReader(stream)
            if reader.fieldnames is None or "hybrid_final_status" not in reader.fieldnames:
                raise ValueError(f"{path}: CSV does not contain hybrid audit columns")
            rows.extend(reader)
    return rows


def mean(rows, column):
    return sum(float(row[column]) for row in rows) / len(rows)


def quantile(values, probability):
    ordered = sorted(values)
    if not ordered:
        return math.nan
    position = (len(ordered) - 1) * probability
    lower = math.floor(position)
    upper = math.ceil(position)
    if lower == upper:
        return ordered[lower]
    return (ordered[lower] * (upper - position) +
            ordered[upper] * (position - lower))


def print_summary(rows, derivative_cost_ratio):
    groups = [("all", rows)]
    groups.extend(
        (call_site, [row for row in rows if row["call_site"] == call_site])
        for call_site in sorted({row["call_site"] for row in rows}))

    print(f"derivative_cost_ratio={derivative_cost_ratio:.6g}")
    print()
    print("| group | calls | algorithm | converged | success | mean F | mean D | "
          "equivalent F | Newton fallback |")
    print("|---|---:|---|---:|---:|---:|---:|---:|---:|")
    for group_name, group_rows in groups:
        for algorithm, status_column, function_column, derivative_column, _ in ALGORITHMS:
            statuses = Counter(row[status_column] for row in group_rows)
            converged = statuses["converged"]
            function_evaluations = mean(group_rows, function_column)
            derivative_evaluations = (
                mean(group_rows, derivative_column) if derivative_column else 0.0)
            equivalent = (function_evaluations + derivative_cost_ratio *
                          derivative_evaluations)
            fallback_count = (
                sum(int(row["hybrid_used_newton_fallback"])
                    for row in group_rows)
                if algorithm == "endpoint_secant_newton_fallback" else 0)
            print(
                f"| {group_name} | {len(group_rows)} | {algorithm} | "
                f"{converged} | {100 * converged / len(group_rows):.6f}% | "
                f"{function_evaluations:.6f} | {derivative_evaluations:.6f} | "
                f"{equivalent:.6f} | {fallback_count} |")

    print()
    print("| algorithm | compared roots | absolute root difference p99 | maximum |")
    print("|---|---:|---:|---:|")
    for algorithm, status_column, _, _, x_column in ALGORITHMS:
        differences = [
            abs(float(row[x_column]) - float(row["legacy_x"]))
            for row in rows
            if row[status_column] == "converged" and
            row["legacy_status"] == "returned" and
            math.isfinite(float(row[x_column])) and
            math.isfinite(float(row["legacy_x"]))
        ]
        print(f"| {algorithm} | {len(differences)} | "
              f"{quantile(differences, 0.99):.12g} | "
              f"{max(differences, default=math.nan):.12g} |")


def main():
    arguments = parse_arguments()
    rows = load_rows(arguments.csv)
    if not rows:
        raise ValueError("no audit rows found")
    print_summary(rows, arguments.derivative_cost_ratio)


if __name__ == "__main__":
    main()
