"""Publication-ready outputs: SVG figures and a self-contained HTML report."""

from __future__ import annotations

import html
import re
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

from .scoring import TOOL_RULES, funnel_summary, tool_availability

TIER_COLOURS = {
    "High": "#b2182b",
    "Moderate": "#ef8a62",
    "Low": "#67a9cf",
    "Insufficient evidence": "#bdbdbd",
}

CAVEAT = (
    "This report prioritises variants for follow-up using in silico evidence "
    "only. It is not a clinical pathogenicity classification, not an ACMG/AMP "
    "interpretation, and not a substitute for population, segregation, or "
    "functional data. Missing evidence is reported as missing and is never "
    "treated as benign evidence."
)


def _style_axis(ax: plt.Axes) -> None:
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(labelsize=9)


def figure_tier_counts(scored: pd.DataFrame, path: Path) -> Path:
    counts = scored["tier"].value_counts()
    tiers = [t for t in TIER_COLOURS if counts.get(t, 0) > 0]
    fig, ax = plt.subplots(figsize=(6.2, 3.8))
    bars = ax.bar(
        tiers,
        [int(counts[t]) for t in tiers],
        color=[TIER_COLOURS[t] for t in tiers],
        edgecolor="white",
    )
    ax.bar_label(bars, padding=2, fontsize=9)
    ax.set_ylabel("Variants")
    ax.set_title("Variants by prioritisation tier", fontsize=11, loc="left")
    ax.set_ylim(0, max(int(counts[t]) for t in tiers) * 1.18)
    plt.setp(ax.get_xticklabels(), rotation=12, ha="right")
    _style_axis(ax)
    fig.tight_layout()
    fig.savefig(path, format="svg")
    plt.close(fig)
    return path


def figure_consensus_vs_evidence(scored: pd.DataFrame, path: Path) -> Path:
    fig, ax = plt.subplots(figsize=(6.2, 3.8))
    for tier, colour in TIER_COLOURS.items():
        subset = scored[scored["tier"] == tier].dropna(subset=["consensus_score"])
        if subset.empty:
            continue
        ax.scatter(
            subset["decisive_tools"],
            subset["consensus_score"],
            s=55,
            color=colour,
            edgecolors="white",
            linewidths=0.7,
            label=tier,
            zorder=3,
        )
    ax.axhline(0.75, color="#636363", linestyle="--", linewidth=0.9)
    ax.axhline(0.5, color="#969696", linestyle=":", linewidth=0.9)
    ax.set_xlabel("Decisive tools (damaging or supporting votes)")
    ax.set_ylabel("Weighted consensus score")
    ax.set_ylim(-0.04, 1.08)
    ax.set_title("Consensus score versus amount of decisive evidence",
                 fontsize=11, loc="left")
    ax.grid(axis="y", color="#e5e5e5", linewidth=0.7, zorder=0)
    if ax.get_legend_handles_labels()[0]:
        ax.legend(frameon=False, fontsize=8, loc="lower right")
    _style_axis(ax)
    fig.tight_layout()
    fig.savefig(path, format="svg")
    plt.close(fig)
    return path


def figure_funnel(funnel: pd.DataFrame, path: Path) -> Path:
    fig, ax = plt.subplots(figsize=(6.6, 3.6))
    labels = [re.sub(r"\s*\(.*\)$", "", s) for s in funnel["stage"]]
    bars = ax.barh(labels[::-1], funnel["variants_retained"][::-1],
                   color="#2c7fb8", edgecolor="white")
    ax.bar_label(bars, padding=3, fontsize=9)
    ax.set_xlabel("Variants retained")
    ax.set_title("Prioritisation funnel", fontsize=11, loc="left")
    _style_axis(ax)
    fig.tight_layout()
    fig.savefig(path, format="svg")
    plt.close(fig)
    return path


def make_figures(scored: pd.DataFrame, funnel: pd.DataFrame,
                 outdir: Path) -> dict[str, Path]:
    figdir = outdir / "figures"
    figdir.mkdir(parents=True, exist_ok=True)
    return {
        "tier_counts": figure_tier_counts(scored, figdir / "tier_counts.svg"),
        "consensus_vs_evidence": figure_consensus_vs_evidence(
            scored, figdir / "consensus_vs_evidence.svg"
        ),
        "funnel": figure_funnel(funnel, figdir / "funnel.svg"),
    }


def _inline_svg(path: Path) -> str:
    text = path.read_text(encoding="utf-8")
    text = re.sub(r"<\?xml[^>]*\?>", "", text)
    text = re.sub(r"<!DOCTYPE[^>]*>", "", text)
    return text.strip()


def _table(df: pd.DataFrame) -> str:
    return df.to_html(index=False, border=0, classes="data", escape=True)


def write_html_report(scored: pd.DataFrame, funnel: pd.DataFrame,
                      figures: dict[str, Path], path: Path,
                      title: str = "Missense variant prioritisation report") -> Path:
    display_cols = [
        c for c in (
            "rank", "variant_id", "gene", "protein_change", "tier",
            "consensus_score", "damaging_votes", "supporting_votes",
            "neutral_votes", "decisive_tools", "evidence_present",
            "evidence_coverage",
        ) if c in scored.columns
    ]
    thresholds = pd.DataFrame(
        [
            {
                "tool": rule.label,
                "weight": rule.weight,
                "damaging vote": rule.damaging_rule,
                "supporting-benign vote": rule.supporting_rule,
                "note": rule.note,
            }
            for rule in TOOL_RULES
        ]
    )
    tier_counts = (
        scored["tier"].value_counts().rename_axis("tier").reset_index(name="variants")
    )
    figure_blocks = "\n".join(
        f'<figure>{_inline_svg(p)}<figcaption>{html.escape(name.replace("_", " "))}'
        f" (also saved as figures/{p.name})</figcaption></figure>"
        for name, p in figures.items()
    )
    document = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>{html.escape(title)}</title>
<style>
body {{ font-family: -apple-system, "Segoe UI", Roboto, Helvetica, Arial, sans-serif;
       margin: 2rem auto; max-width: 960px; padding: 0 1rem; color: #1a1a1a;
       line-height: 1.5; }}
h1 {{ font-size: 1.5rem; }} h2 {{ font-size: 1.15rem; margin-top: 2rem; }}
table.data {{ border-collapse: collapse; width: 100%; font-size: 0.85rem;
              margin: 0.75rem 0; }}
table.data th, table.data td {{ border-bottom: 1px solid #ddd;
              padding: 0.35rem 0.5rem; text-align: left; vertical-align: top; }}
table.data th {{ background: #f4f4f4; }}
.caveat {{ background: #fff8e1; border-left: 4px solid #f0ad4e;
           padding: 0.75rem 1rem; }}
figure {{ margin: 1rem 0; }} figure svg {{ max-width: 100%; height: auto; }}
figcaption {{ color: #555; font-size: 0.85rem; text-transform: capitalize; }}
footer {{ color: #555; font-size: 0.85rem; margin-top: 2.5rem;
          border-top: 1px solid #ddd; padding-top: 0.75rem; }}
</style>
</head>
<body>
<h1>{html.escape(title)}</h1>
<p>{len(scored)} variant(s) scored with a transparent, threshold-based
consensus of in silico evidence. The consensus score is the weighted share of
decisive votes that are damaging; conservation and stability carry half
weight because they are supportive context rather than pathogenicity
predictors.</p>
<p class="caveat"><strong>Interpretation:</strong> {html.escape(CAVEAT)}</p>

<h2>Prioritisation funnel</h2>
{_table(funnel)}

<h2>Tier summary</h2>
{_table(tier_counts)}

<h2>Ranked variants</h2>
{_table(scored[display_cols])}

<h2>Evidence availability by tool</h2>
{_table(tool_availability(scored))}

<h2>Figures</h2>
{figure_blocks}

<h2>Thresholds used</h2>
{_table(thresholds)}
<p>Variants with fewer than three decisive tools are labelled
<em>Insufficient evidence</em> regardless of score. The High tier additionally
requires at least four decisive tools and a consensus score of at least 0.75;
Moderate requires a score of at least 0.50; otherwise the tier is Low.</p>

<footer>Generated by missense-variant-prioritization-toolkit. Prioritisation
only — not a clinical classification.</footer>
</body>
</html>
"""
    path.write_text(document, encoding="utf-8")
    return path
