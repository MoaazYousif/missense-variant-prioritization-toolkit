"""Command-line interface.

Example
-------
    mvpt prioritize --input examples/synthetic_variants.csv --outdir results
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

from . import __version__
from .report import make_figures, write_html_report
from .scoring import funnel_summary, score_variants


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="mvpt",
        description=(
            "Prioritise missense variants from in silico evidence using a "
            "transparent consensus score. Prioritisation only: this is not a "
            "clinical pathogenicity classification."
        ),
    )
    parser.add_argument("--version", action="version",
                        version=f"%(prog)s {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    prio = sub.add_parser(
        "prioritize",
        help="Score, rank, and report on a CSV of variants and evidence.",
    )
    prio.add_argument("--input", required=True, type=Path,
                      help="Input CSV (see README for the schema).")
    prio.add_argument("--outdir", required=True, type=Path,
                      help="Directory for ranked CSV, funnel CSV, HTML "
                           "report, and SVG figures.")
    prio.add_argument("--title", default="Missense variant prioritisation report",
                      help="Title used in the HTML report.")
    return parser


def run_prioritize(input_path: Path, outdir: Path, title: str) -> dict[str, Path]:
    if not input_path.is_file():
        raise FileNotFoundError(f"Input file not found: {input_path}")
    df = pd.read_csv(input_path)
    scored = score_variants(df)
    funnel = funnel_summary(scored)

    outdir.mkdir(parents=True, exist_ok=True)
    outputs = {
        "ranked_csv": outdir / "ranked_variants.csv",
        "funnel_csv": outdir / "funnel.csv",
        "html_report": outdir / "report.html",
    }
    scored.to_csv(outputs["ranked_csv"], index=False)
    funnel.to_csv(outputs["funnel_csv"], index=False)
    figures = make_figures(scored, funnel, outdir)
    write_html_report(scored, funnel, figures, outputs["html_report"], title=title)
    outputs.update({f"figure_{k}": v for k, v in figures.items()})
    return outputs


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    if args.command == "prioritize":
        try:
            outputs = run_prioritize(args.input, args.outdir, args.title)
        except (FileNotFoundError, ValueError) as exc:
            print(f"Error: {exc}", file=sys.stderr)
            return 2
        for name, path in outputs.items():
            print(f"{name}: {path}")
        return 0
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
