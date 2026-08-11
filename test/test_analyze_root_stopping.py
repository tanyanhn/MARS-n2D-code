#!/usr/bin/env python3

import csv
import tempfile
import unittest
from decimal import Decimal
from pathlib import Path

import analyze_root_stopping as audit


class RootStoppingAuditTest(unittest.TestCase):
    def test_binary64_round_trip_and_reference_refinement(self):
        coefficients = [
            audit.binary64_decimal("-0.08"),
            audit.binary64_decimal("0.66"),
            audit.binary64_decimal("-1.5"),
            audit.binary64_decimal("1"),
        ]
        reference = audit.refine_reference(
            coefficients, audit.binary64_decimal("0.5"))
        self.assertLess(abs(reference.parameter - Decimal("0.5")),
                        Decimal("1e-15"))
        self.assertLess(reference.residual, Decimal("1e-60"))
        self.assertNotEqual(audit.binary64_decimal("0.1"), Decimal("0.1"))
        coefficient_text = "0.999993526703896740138"
        self.assertEqual(audit.recorded_coefficient_decimal(coefficient_text),
                         Decimal(coefficient_text))
        self.assertNotEqual(
            audit.recorded_coefficient_decimal(coefficient_text),
            audit.binary64_decimal(coefficient_text))

    def test_horner_bound_covers_exact_binary_root(self):
        coefficients = [audit.binary64_decimal("-0.375"), Decimal(1)]
        parameter = audit.binary64_decimal("0.375")
        self.assertEqual(audit.horner(coefficients, parameter), 0)
        self.assertGreater(audit.horner_roundoff_bound(
            coefficients, parameter), 0)
        self.assertEqual(
            audit.quantile([Decimal("1"), Decimal("3")], 0.5),
            Decimal("2.0"))

    def test_csv_analysis_reports_exact_synthetic_roots(self):
        header = [
            "sequence", "call_site", "coefficient_count", "coefficients",
            "initial_value", "residual_tolerance", "max_iterations",
            "has_expected_domain", "lower_bound", "upper_bound",
            "legacy_status", "legacy_x", "legacy_fx", "newton_status",
            "newton_x", "secant_endpoint_status", "secant_endpoint_x",
            "secant_local_status", "secant_local_x",
            "hybrid_final_status", "hybrid_x",
        ]
        row = [
            "1", "grid_line_spline", "2", "-0.375;1", "0.5", "1e-12",
            "20", "1", "0", "1", "returned", "0.375", "0",
            "converged", "0.375", "converged", "0.375", "converged",
            "0.375", "converged", "0.375",
        ]
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "synthetic.csv"
            with path.open("w", newline="") as stream:
                writer = csv.writer(stream)
                writer.writerow(header)
                writer.writerow(row)
            result = audit.analyze([path])

        self.assertEqual(result["total_rows"], 1)
        self.assertEqual(result["reference_failures"], 0)
        self.assertEqual(result["reference_outside_domain"], 0)
        self.assertEqual(result["reference_outside_by_call_site"], {})
        self.assertEqual(result["algorithms"], [
            "legacy", "newton", "endpoint_secant", "local_secant", "hybrid"
        ])
        for algorithm in result["algorithms"]:
            metrics = result["metrics"][("all", algorithm)]
            self.assertEqual(metrics.compared, 1)
            self.assertEqual(metrics.exact_residual_violations, 0)
            self.assertEqual(metrics.normalized_parameter_over_threshold, 0)


if __name__ == "__main__":
    unittest.main()
