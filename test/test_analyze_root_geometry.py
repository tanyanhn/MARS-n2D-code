#!/usr/bin/env python3

import csv
import tempfile
import unittest
from decimal import Decimal
from pathlib import Path

import analyze_root_geometry as geometry


class RootGeometryAuditTest(unittest.TestCase):
    def test_caller_actions_match_cutcell_and_point_location_rules(self):
        zero = Decimal(0)
        one = Decimal(1)
        tolerance = Decimal("0.1")
        self.assertEqual(
            geometry.caller_parameter_action(
                "grid_line_spline", Decimal("0.5"), zero, one, tolerance),
            (Decimal("0.5"), "insert"))
        self.assertEqual(
            geometry.caller_parameter_action(
                "grid_line_spline", zero, zero, one, tolerance),
            (zero, "reject"))
        self.assertEqual(
            geometry.caller_parameter_action(
                "point_location", Decimal("0.05"), zero, one, tolerance),
            (zero, "clamp_lower"))
        self.assertEqual(
            geometry.caller_parameter_action(
                "point_location", -tolerance, zero, one, tolerance),
            (zero, "clamp_lower"))
        self.assertEqual(
            geometry.caller_parameter_action(
                "point_location", one + tolerance, zero, one, tolerance),
            (one, "clamp_upper"))
        self.assertEqual(
            geometry.caller_parameter_action(
                "point_location", Decimal("-0.2"), zero, one, tolerance),
            (None, "retry"))
        self.assertEqual(
            geometry.caller_parameter_action(
                "point_location", Decimal("-0.2"), zero, one, tolerance, 1),
            (None, "bisect"))

    def test_point_relation_reproduces_local_normal_sign(self):
        coefficients = [Decimal("-0.5"), Decimal(1)]
        auxiliary = [Decimal(0), Decimal(1)]
        self.assertEqual(
            geometry.point_location_relation(
                coefficients, auxiliary, Decimal("0.4"), Decimal("0.5"),
                Decimal("1e-12")),
            "negative")
        self.assertEqual(
            geometry.point_location_relation(
                coefficients, auxiliary, Decimal("0.5"), Decimal("0.5"),
                Decimal("1e-12")),
            "on")

    def test_enriched_csv_maps_identical_returns_to_zero_drift(self):
        header = [
            "sequence", "call_site", "candidate_id",
            "candidate_curve_index", "candidate_segment_index",
            "candidate_query_index", "candidate_coordinate_index",
            "candidate_discrete_index", "candidate_attempt_index",
            "domain_source", "initial_source", "has_primary_target",
            "primary_target", "auxiliary_coefficient_count",
            "auxiliary_coefficients", "has_auxiliary_target",
            "auxiliary_target", "coefficient_count", "coefficients",
            "initial_value", "residual_tolerance", "max_iterations",
            "has_expected_domain", "lower_bound", "upper_bound",
            "legacy_status", "legacy_x", "newton_status", "newton_x",
            "secant_endpoint_status", "secant_endpoint_x",
            "secant_local_status", "secant_local_x",
            "hybrid_final_status", "hybrid_x",
        ]
        row = [
            "1", "grid_line_spline", "1", "0", "2", "-1", "0", "7",
            "0", "monotonic_curve_piece", "segment_midpoint", "1",
            "0.375", "2", "0;2", "0", "nan", "2", "-0.375;1",
            "0.5", "1e-12", "20", "1", "0", "1", "returned",
            "0.375", "converged", "0.375", "converged", "0.375",
            "converged", "0.375", "converged", "0.375",
        ]
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "geometry.csv"
            with path.open("w", newline="") as stream:
                writer = csv.writer(stream)
                writer.writerow(header)
                writer.writerow(row)
            result = geometry.analyze([path], require_complete_metadata=True)

        self.assertEqual(result["total_rows"], 1)
        self.assertEqual(result["reference_failures"], 0)
        self.assertEqual(result["metadata_missing"]["grid_line_spline"], 0)
        self.assertEqual(result["candidate_counts"]["grid_line_spline"], 1)
        for algorithm in result["algorithms"]:
            metrics = result["metrics"][("grid_line_spline", algorithm)]
            self.assertEqual(metrics.compared, 1)
            self.assertEqual(metrics.action_mismatches, 0)
            self.assertEqual(metrics.curve_point_drift_over_tolerance, 0)


if __name__ == "__main__":
    unittest.main()
