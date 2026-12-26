"""CLI smoke tests: run the full pipeline on the synthetic example."""

import tempfile
import unittest
from pathlib import Path

import pandas as pd

from missense_variant_toolkit.cli import main

EXAMPLE = (
    Path(__file__).resolve().parents[1] / "examples" / "synthetic_variants.csv"
)


class TestCli(unittest.TestCase):
    def test_prioritize_example(self):
        with tempfile.TemporaryDirectory() as tmp:
            outdir = Path(tmp) / "results"
            code = main(
                ["prioritize", "--input", str(EXAMPLE), "--outdir", str(outdir)]
            )
            self.assertEqual(code, 0)
            for name in ("ranked_variants.csv", "funnel.csv", "report.html"):
                self.assertTrue((outdir / name).is_file(), name)
            for name in ("tier_counts.svg", "consensus_vs_evidence.svg",
                         "funnel.svg"):
                svg = outdir / "figures" / name
                self.assertTrue(svg.is_file(), name)
                self.assertIn("<svg", svg.read_text(encoding="utf-8"))

            ranked = pd.read_csv(outdir / "ranked_variants.csv")
            self.assertEqual(len(ranked), 12)
            self.assertEqual(ranked.loc[0, "tier"], "High")
            # The variant with no evidence must not be called benign/Low.
            no_evidence = ranked[ranked["variant_id"] == "DEMO008"].iloc[0]
            self.assertEqual(no_evidence["tier"], "Insufficient evidence")

            report = (outdir / "report.html").read_text(encoding="utf-8")
            self.assertIn("not a clinical pathogenicity classification", report)

    def test_missing_input_returns_error_code(self):
        with tempfile.TemporaryDirectory() as tmp:
            code = main(
                [
                    "prioritize",
                    "--input", str(Path(tmp) / "nope.csv"),
                    "--outdir", str(Path(tmp) / "out"),
                ]
            )
            self.assertEqual(code, 2)


if __name__ == "__main__":
    unittest.main()
