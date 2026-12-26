#!/usr/bin/env python3

import argparse
import csv
import math
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from decimal import Decimal, localcontext
from pathlib import Path

import analyze_root_stopping as stopping


SUPPORTED_CALL_SITES = ("grid_line_spline", "point_location")


def parse_arguments():
    parser = argparse.ArgumentParser(
        description=(
            "Map recorded scalar-root returns to local curve geometry evidence."
        ))
    parser.add_argument("csv", nargs="+", type=Path)
    parser.add_argument("--precision", type=int, default=80)
    parser.add_argument("--expect-rows", type=int)
    parser.add_argument("--require-complete-reference", action="store_true")
    parser.add_argument("--require-complete-metadata", action="store_true")
    return parser.parse_args()


def parse_recorded_decimal(text):
    return Decimal(text)


def parse_auxiliary_coefficients(row):
    if not row["auxiliary_coefficients"]:
        return []
    return [parse_recorded_decimal(value)
            for value in row["auxiliary_coefficients"].split(";")]


def caller_parameter_action(call_site, parameter, lower, upper, tolerance,
                            attempt_index=0):
    if call_site == "grid_line_spline":
        return parameter, ("insert" if lower < parameter < upper else "reject")

    lower_threshold = lower + tolerance
    upper_threshold = upper - tolerance
    if parameter < lower_threshold or parameter > upper_threshold:
        if lower - tolerance <= parameter < lower_threshold:
            return lower, "clamp_lower"
        if upper_threshold < parameter <= upper + tolerance:
            return upper, "clamp_upper"
        return None, "retry" if attempt_index == 0 else "bisect"
    return parameter, "interior"


def curve_point(coefficients, auxiliary_coefficients, primary_target,
                parameter):
    return (
        primary_target + stopping.horner(coefficients, parameter),
        stopping.horner(auxiliary_coefficients, parameter),
    )


def curve_point_distance(left, right):
    dx = left[0] - right[0]
    dy = left[1] - right[1]
    return (dx * dx + dy * dy).sqrt()


def point_location_relation(coefficients, auxiliary_coefficients,
                            auxiliary_target, parameter, tolerance):
    auxiliary_offset = (
        stopping.horner(auxiliary_coefficients, parameter) - auxiliary_target)
    if abs(auxiliary_offset) <= tolerance:
        return "on"
    dx = stopping.derivative_horner(coefficients, parameter)
    # PointsLocater stores aim={query_x, curve_y(parameter)}, so the vector
    # tested against normal={dy,-dx} has an exactly zero x component even when
    # the scalar polynomial residual is nonzero.
    signed_numerator = -dx * auxiliary_offset
    return "positive" if signed_numerator > 0 else "negative"


@dataclass
class GeometryMetrics:
    compared: int = 0
    action_mismatches: int = 0
    geometry_compared: int = 0
    curve_point_drift_over_tolerance: int = 0
    relation_compared: int = 0
    relation_mismatches: int = 0
    curve_point_drifts: list = field(default_factory=list)
    drift_tolerance_ratios: list = field(default_factory=list)

    def add(self, call_site, coefficients, auxiliary_coefficients,
            primary_target, auxiliary_target, reference_parameter,
            returned_parameter, lower, upper, tolerance, attempt_index):
        reference_parameter, reference_action = caller_parameter_action(
            call_site, reference_parameter, lower, upper, tolerance,
            attempt_index)
        returned_parameter, returned_action = caller_parameter_action(
            call_site, returned_parameter, lower, upper, tolerance,
            attempt_index)

        self.compared += 1
        self.action_mismatches += returned_action != reference_action
        if reference_parameter is None or returned_parameter is None:
            return

        reference_point = curve_point(
            coefficients, auxiliary_coefficients, primary_target,
            reference_parameter)
        returned_point = curve_point(
            coefficients, auxiliary_coefficients, primary_target,
            returned_parameter)
        drift = curve_point_distance(reference_point, returned_point)
        self.geometry_compared += 1
        self.curve_point_drift_over_tolerance += drift > tolerance
        self.curve_point_drifts.append(float(drift))
        if tolerance > 0:
            self.drift_tolerance_ratios.append(float(drift / tolerance))

        if call_site == "point_location":
            reference_relation = point_location_relation(
                coefficients, auxiliary_coefficients, auxiliary_target,
                reference_parameter, tolerance)
            returned_relation = point_location_relation(
                coefficients, auxiliary_coefficients, auxiliary_target,
                returned_parameter, tolerance)
            self.relation_compared += 1
            self.relation_mismatches += (
                returned_relation != reference_relation)


def metadata_is_complete(row):
    if (int(row["candidate_id"]) <= 0 or
            int(row["candidate_curve_index"]) < 0 or
            int(row["candidate_segment_index"]) < 0 or
            int(row["candidate_coordinate_index"]) < 0 or
            row["domain_source"] != "monotonic_curve_piece" or
            row["initial_source"] == "unspecified" or
            row["has_primary_target"] != "1" or
            int(row["auxiliary_coefficient_count"]) <= 0):
        return False
    if row["call_site"] == "point_location":
        return (int(row["candidate_query_index"]) >= 0 and
                row["has_auxiliary_target"] == "1")
    return (int(row["candidate_discrete_index"]) !=
            -(2 ** 31))


def _analyze(paths, precision, require_complete_metadata):
    metrics = defaultdict(GeometryMetrics)
    call_counts = Counter()
    candidate_ids = defaultdict(set)
    attempt_sources = Counter()
    reference_actions = Counter()
    metadata_missing = Counter()
    reference_failures = 0
    total_rows = 0
    algorithm_specifications = None

    for path in paths:
        with path.open(newline="") as stream:
            reader = csv.DictReader(stream)
            if reader.fieldnames is None:
                raise ValueError(f"{path}: CSV has no header")
            required_fields = {
                "candidate_id", "candidate_curve_index",
                "candidate_segment_index", "candidate_query_index",
                "candidate_coordinate_index", "candidate_discrete_index",
                "candidate_attempt_index", "domain_source", "initial_source",
                "has_primary_target", "primary_target",
                "auxiliary_coefficient_count", "auxiliary_coefficients",
                "has_auxiliary_target", "auxiliary_target",
            }
            missing_fields = required_fields.difference(reader.fieldnames)
            if missing_fields:
                raise ValueError(
                    f"{path}: missing geometry fields: " +
                    ",".join(sorted(missing_fields)))
            current_algorithms = stopping.available_algorithms(
                reader.fieldnames)
            if algorithm_specifications is None:
                algorithm_specifications = current_algorithms
            elif current_algorithms != algorithm_specifications:
                raise ValueError(f"{path}: inconsistent algorithm columns")

            for row in reader:
                total_rows += 1
                call_site = row["call_site"]
                if call_site not in SUPPORTED_CALL_SITES:
                    continue
                call_counts[call_site] += 1
                if not metadata_is_complete(row):
                    metadata_missing[call_site] += 1
                    continue
                # Candidate ids are process-local and therefore scoped to the
                # CSV file when several independently collected files are read.
                candidate_ids[call_site].add(
                    (str(path.resolve()), int(row["candidate_id"])))
                attempt_sources[(call_site, row["initial_source"])] += 1

                coefficients = stopping.parse_coefficients(row)
                auxiliary_coefficients = parse_auxiliary_coefficients(row)
                primary_target = parse_recorded_decimal(row["primary_target"])
                auxiliary_target = (
                    parse_recorded_decimal(row["auxiliary_target"])
                    if row["has_auxiliary_target"] == "1" else Decimal(0))
                lower = stopping.binary64_decimal(row["lower_bound"])
                upper = stopping.binary64_decimal(row["upper_bound"])
                tolerance = stopping.binary64_decimal(
                    row["residual_tolerance"])
                attempt_index = int(row["candidate_attempt_index"])
                legacy_parameter = stopping.binary64_decimal(row["legacy_x"])
                try:
                    reference = stopping.refine_reference(
                        coefficients, legacy_parameter, precision)
                except ArithmeticError:
                    reference_failures += 1
                    continue

                _, reference_action = caller_parameter_action(
                    call_site, reference.parameter, lower, upper, tolerance,
                    attempt_index)
                reference_actions[(call_site, reference_action)] += 1

                for algorithm, status_column, success_status, x_column in (
                        algorithm_specifications):
                    if row[status_column] != success_status:
                        continue
                    returned = stopping.binary64_decimal(row[x_column])
                    metrics[(call_site, algorithm)].add(
                        call_site, coefficients, auxiliary_coefficients,
                        primary_target, auxiliary_target, reference.parameter,
                        returned, lower, upper, tolerance, attempt_index)

    if require_complete_metadata and sum(metadata_missing.values()):
        raise ValueError(
            f"{sum(metadata_missing.values())} supported rows lack metadata")
    return {
        "total_rows": total_rows,
        "call_counts": call_counts,
        "candidate_counts": {
            site: len(candidate_ids[site]) for site in call_counts},
        "attempt_sources": attempt_sources,
        "reference_actions": reference_actions,
        "metadata_missing": metadata_missing,
        "reference_failures": reference_failures,
        "algorithms": [item[0] for item in algorithm_specifications or []],
        "metrics": metrics,
    }


def analyze(paths, precision=80, require_complete_metadata=False):
    with localcontext() as context:
        context.prec = precision
        return _analyze(paths, precision, require_complete_metadata)


def print_report(result):
    print(f"rows={result['total_rows']}")
    print("supported_call_counts=" + ",".join(
        f"{site}:{result['call_counts'][site]}"
        for site in SUPPORTED_CALL_SITES))
    print("candidate_counts=" + ",".join(
        f"{site}:{result['candidate_counts'].get(site, 0)}"
        for site in SUPPORTED_CALL_SITES))
    print(f"reference_failures={result['reference_failures']}")
    print("metadata_missing=" + ",".join(
        f"{site}:{result['metadata_missing'][site]}"
        for site in SUPPORTED_CALL_SITES))
    print("attempt_sources=" + ",".join(
        f"{site}/{source}:{count}"
        for (site, source), count in sorted(
            result["attempt_sources"].items())))
    print("reference_actions=" + ",".join(
        f"{site}/{action}:{count}"
        for (site, action), count in sorted(
            result["reference_actions"].items())))
    print()
    print("Curve-point drift is a local two-coordinate postcondition. Point-"
          "location relation reproduces the local candidate's tolerance and "
          "normal-sign rule, but not global closest-candidate selection.")
    print()
    print("| call site | algorithm | compared | action mismatch | geometry "
          "compared | drift > tolerance | drift/tol p99 | maximum | absolute "
          "drift maximum | relation compared | relation mismatch |")
    print("|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
    for call_site in SUPPORTED_CALL_SITES:
        for algorithm in result["algorithms"]:
            item = result["metrics"].get((call_site, algorithm))
            if item is None or item.compared == 0:
                continue
            print(
                f"| {call_site} | {algorithm} | {item.compared} | "
                f"{item.action_mismatches} | {item.geometry_compared} | "
                f"{item.curve_point_drift_over_tolerance} | "
                f"{stopping.quantile(item.drift_tolerance_ratios, 0.99):.6g} | "
                f"{max(item.drift_tolerance_ratios, default=math.nan):.6g} | "
                f"{max(item.curve_point_drifts, default=math.nan):.6g} | "
                f"{item.relation_compared} | {item.relation_mismatches} |")


def main():
    arguments = parse_arguments()
    if arguments.precision < 40:
        raise ValueError("precision must be at least 40 decimal digits")
    result = analyze(arguments.csv, arguments.precision,
                     arguments.require_complete_metadata)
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
