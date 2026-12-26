"""Transparent consensus scoring for in silico missense-variant evidence.

Design principles
-----------------
* Missing evidence is never treated as benign evidence. A tool that was not
  run simply does not vote, and variants with too few decisive tools are
  labelled ``Insufficient evidence`` rather than forced into a tier.
* Every threshold is documented in :data:`TOOL_RULES` and in the README, so a
  reviewer can reproduce or challenge each vote.
* The output is a *prioritisation* for follow-up, not a clinical
  pathogenicity classification and not an ACMG/AMP interpretation.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np
import pandas as pd

REQUIRED_COLUMNS = ("variant_id", "gene", "protein_change")

# Vote labels
DAMAGING = "damaging"
SUPPORTING = "supporting_benign"
NEUTRAL = "neutral"
MISSING = "missing"


@dataclass(frozen=True)
class ToolRule:
    """How one evidence source is converted into a vote."""

    key: str
    label: str
    columns: tuple[str, ...]
    weight: float
    damaging_rule: str
    supporting_rule: str
    note: str


TOOL_RULES: tuple[ToolRule, ...] = (
    ToolRule(
        key="sift",
        label="SIFT",
        columns=("sift_score",),
        weight=1.0,
        damaging_rule="score <= 0.05",
        supporting_rule="score > 0.05",
        note="SIFT scores range from 0 to 1; lower means less tolerated.",
    ),
    ToolRule(
        key="polyphen2",
        label="PolyPhen-2",
        columns=("polyphen2_score", "polyphen2_class"),
        weight=1.0,
        damaging_rule="score >= 0.85, or class 'probably_damaging'",
        supporting_rule="score < 0.15, or class 'benign'",
        note="Scores between 0.15 and 0.85 ('possibly damaging') are neutral: "
        "recorded as evidence but cast no decisive vote.",
    ),
    ToolRule(
        key="cadd",
        label="CADD",
        columns=("cadd_phred",),
        weight=1.0,
        damaging_rule="PHRED >= 20",
        supporting_rule="PHRED < 10",
        note="PHRED 20 corresponds roughly to the top 1% most deleterious "
        "predicted substitutions genome-wide. PHRED 10-20 is neutral.",
    ),
    ToolRule(
        key="provean",
        label="PROVEAN",
        columns=("provean_score",),
        weight=1.0,
        damaging_rule="score <= -2.5",
        supporting_rule="score > -2.5",
        note="Uses the conventional PROVEAN cutoff of -2.5.",
    ),
    ToolRule(
        key="mutpred2",
        label="MutPred2",
        columns=("mutpred2_score",),
        weight=1.0,
        damaging_rule="score >= 0.5",
        supporting_rule="score < 0.5",
        note="MutPred2 outputs a probability-like score between 0 and 1.",
    ),
    ToolRule(
        key="alphamissense",
        label="AlphaMissense",
        columns=("alphamissense_score",),
        weight=1.0,
        damaging_rule="score >= 0.564 (likely pathogenic)",
        supporting_rule="score <= 0.34 (likely benign)",
        note="Scores between 0.34 and 0.564 are ambiguous and cast no "
        "decisive vote, following the published AlphaMissense classes.",
    ),
    ToolRule(
        key="conservation",
        label="Conservation",
        columns=("conservation_score", "consurf_score"),
        weight=0.5,
        damaging_rule="normalised conservation >= 0.8, or ConSurf grade >= 7",
        supporting_rule="normalised conservation <= 0.3, or ConSurf grade <= 3",
        note="Conservation is supportive context, not a pathogenicity "
        "predictor, so it carries half weight. Intermediate values are neutral.",
    ),
    ToolRule(
        key="stability",
        label="Stability (ddG)",
        columns=("stability_ddg",),
        weight=0.5,
        damaging_rule="ddG >= +1.0 kcal/mol (destabilising)",
        supporting_rule="ddG <= -1.0 kcal/mol (stabilising)",
        note="Sign convention for this toolkit: positive ddG means "
        "destabilising. Harmonise the sign of your source tool before input; "
        "tools differ. Values between -1 and +1 are neutral. Half weight.",
    ),
)

RULES_BY_KEY = {rule.key: rule for rule in TOOL_RULES}
TOTAL_WEIGHT = sum(rule.weight for rule in TOOL_RULES)

# Minimum number of decisive (damaging or supporting) tools before a variant
# may leave the "Insufficient evidence" tier.
MIN_DECISIVE_TOOLS = 3
# Minimum decisive tools for the High tier, so that 3/3 agreement is not
# presented with the same confidence as 7/8 agreement.
MIN_DECISIVE_FOR_HIGH = 4

TIER_ORDER = {"High": 0, "Moderate": 1, "Low": 2, "Insufficient evidence": 3}


def _num(value: object) -> Optional[float]:
    """Return a float for numeric input, else None (missing/invalid)."""
    if value is None:
        return None
    try:
        if pd.isna(value):  # type: ignore[arg-type]
            return None
    except (TypeError, ValueError):
        pass
    try:
        return float(value)  # type: ignore[arg-type]
    except (TypeError, ValueError):
        return None


def _text(value: object) -> Optional[str]:
    if value is None:
        return None
    try:
        if pd.isna(value):  # type: ignore[arg-type]
            return None
    except (TypeError, ValueError):
        pass
    text = str(value).strip().lower().replace(" ", "_").replace("-", "_")
    return text or None


def vote_for_tool(key: str, row: pd.Series) -> str:
    """Return the vote of one tool for one variant row.

    Returns one of ``damaging``, ``supporting_benign``, ``neutral`` or
    ``missing``. ``neutral`` means the tool was run but its result falls in
    an intermediate zone; it counts as evidence present but casts no
    decisive vote.
    """
    if key == "sift":
        v = _num(row.get("sift_score"))
        if v is None:
            return MISSING
        return DAMAGING if v <= 0.05 else SUPPORTING

    if key == "polyphen2":
        v = _num(row.get("polyphen2_score"))
        if v is not None:
            if v >= 0.85:
                return DAMAGING
            if v < 0.15:
                return SUPPORTING
            return NEUTRAL
        cls = _text(row.get("polyphen2_class"))
        if cls is None:
            return MISSING
        if cls in {"probably_damaging", "probablydamaging"}:
            return DAMAGING
        if cls == "benign":
            return SUPPORTING
        if cls in {"possibly_damaging", "possiblydamaging"}:
            return NEUTRAL
        return MISSING

    if key == "cadd":
        v = _num(row.get("cadd_phred"))
        if v is None:
            return MISSING
        if v >= 20:
            return DAMAGING
        if v < 10:
            return SUPPORTING
        return NEUTRAL

    if key == "provean":
        v = _num(row.get("provean_score"))
        if v is None:
            return MISSING
        return DAMAGING if v <= -2.5 else SUPPORTING

    if key == "mutpred2":
        v = _num(row.get("mutpred2_score"))
        if v is None:
            return MISSING
        return DAMAGING if v >= 0.5 else SUPPORTING

    if key == "alphamissense":
        v = _num(row.get("alphamissense_score"))
        if v is None:
            return MISSING
        if v >= 0.564:
            return DAMAGING
        if v <= 0.34:
            return SUPPORTING
        return NEUTRAL

    if key == "conservation":
        v = _num(row.get("conservation_score"))
        if v is not None:
            if v >= 0.8:
                return DAMAGING
            if v <= 0.3:
                return SUPPORTING
            return NEUTRAL
        grade = _num(row.get("consurf_score"))
        if grade is None:
            return MISSING
        if grade >= 7:
            return DAMAGING
        if grade <= 3:
            return SUPPORTING
        return NEUTRAL

    if key == "stability":
        v = _num(row.get("stability_ddg"))
        if v is None:
            return MISSING
        if v >= 1.0:
            return DAMAGING
        if v <= -1.0:
            return SUPPORTING
        return NEUTRAL

    raise KeyError(f"Unknown tool key: {key}")


def assign_tier(consensus_score: float, decisive_tools: int) -> str:
    """Assign a prioritisation tier from the consensus score and coverage."""
    if decisive_tools < MIN_DECISIVE_TOOLS or pd.isna(consensus_score):
        return "Insufficient evidence"
    if consensus_score >= 0.75 and decisive_tools >= MIN_DECISIVE_FOR_HIGH:
        return "High"
    if consensus_score >= 0.5:
        return "Moderate"
    return "Low"


def validate_input(df: pd.DataFrame) -> None:
    """Raise ValueError with an actionable message if the input is unusable."""
    missing = [c for c in REQUIRED_COLUMNS if c not in df.columns]
    if missing:
        raise ValueError(
            "Input is missing required column(s): "
            + ", ".join(missing)
            + ". Required columns are: "
            + ", ".join(REQUIRED_COLUMNS)
            + "."
        )
    if df.empty:
        raise ValueError("Input contains no variant rows.")
    if df["variant_id"].astype(str).str.strip().eq("").any():
        raise ValueError("Every row must have a non-empty variant_id.")
    duplicated = df.loc[df["variant_id"].duplicated(keep=False), "variant_id"]
    if not duplicated.empty:
        raise ValueError(
            "variant_id values must be unique; duplicates found: "
            + ", ".join(sorted(map(str, duplicated.unique())))
        )


def score_variants(df: pd.DataFrame) -> pd.DataFrame:
    """Score and rank variants.

    The returned frame keeps the original input columns and adds, per tool,
    a ``<tool>_vote`` column, plus ``evidence_present``, ``decisive_tools``,
    ``damaging_votes``, ``supporting_votes``, ``neutral_votes``,
    ``consensus_score`` (weighted damaging share of decisive votes, 0-1;
    NaN when no tool was decisive), ``evidence_coverage`` (weighted decisive
    evidence as a fraction of the maximum possible), ``tier`` and ``rank``.

    Ranking is by tier (High, Moderate, Low, Insufficient evidence), then
    consensus score, then number of damaging votes, then evidence present,
    then variant_id for determinism.
    """
    validate_input(df)
    out = df.copy()

    votes: dict[str, list[str]] = {rule.key: [] for rule in TOOL_RULES}
    for _, row in out.iterrows():
        for rule in TOOL_RULES:
            votes[rule.key].append(vote_for_tool(rule.key, row))

    evidence_present = np.zeros(len(out), dtype=int)
    decisive_tools = np.zeros(len(out), dtype=int)
    damaging_votes = np.zeros(len(out), dtype=int)
    supporting_votes = np.zeros(len(out), dtype=int)
    neutral_votes = np.zeros(len(out), dtype=int)
    weighted_damaging = np.zeros(len(out), dtype=float)
    weighted_decisive = np.zeros(len(out), dtype=float)

    for rule in TOOL_RULES:
        series = pd.Series(votes[rule.key], index=out.index)
        out[f"{rule.key}_vote"] = series
        evidence_present += (series != MISSING).to_numpy()
        damaging = (series == DAMAGING).to_numpy()
        supporting = (series == SUPPORTING).to_numpy()
        neutral_votes += (series == NEUTRAL).to_numpy()
        damaging_votes += damaging
        supporting_votes += supporting
        decisive_tools += damaging | supporting
        weighted_damaging += damaging * rule.weight
        weighted_decisive += (damaging | supporting) * rule.weight

    with np.errstate(invalid="ignore", divide="ignore"):
        consensus = np.where(
            weighted_decisive > 0, weighted_damaging / weighted_decisive, np.nan
        )

    out["evidence_present"] = evidence_present
    out["decisive_tools"] = decisive_tools
    out["damaging_votes"] = damaging_votes
    out["supporting_votes"] = supporting_votes
    out["neutral_votes"] = neutral_votes
    out["consensus_score"] = np.round(consensus, 4)
    out["evidence_coverage"] = np.round(weighted_decisive / TOTAL_WEIGHT, 4)
    out["tier"] = [
        assign_tier(score, int(decisive))
        for score, decisive in zip(out["consensus_score"], decisive_tools)
    ]

    out["_tier_rank"] = out["tier"].map(TIER_ORDER)
    out = out.sort_values(
        by=[
            "_tier_rank",
            "consensus_score",
            "damaging_votes",
            "evidence_present",
            "variant_id",
        ],
        ascending=[True, False, False, False, True],
        na_position="last",
    ).drop(columns="_tier_rank")
    out = out.reset_index(drop=True)
    out.insert(0, "rank", np.arange(1, len(out) + 1))
    return out


def funnel_summary(scored: pd.DataFrame) -> pd.DataFrame:
    """Counts retained at each stage of the prioritisation funnel."""
    total = len(scored)
    stages = [
        ("Input variants", total),
        (
            "With at least one evidence source",
            int((scored["evidence_present"] >= 1).sum()),
        ),
        (
            f"With at least {MIN_DECISIVE_TOOLS} decisive tools (sufficient evidence)",
            int((scored["decisive_tools"] >= MIN_DECISIVE_TOOLS).sum()),
        ),
        (
            "Consensus score >= 0.50 (Moderate or High tier)",
            int(scored["tier"].isin(["Moderate", "High"]).sum()),
        ),
        ("High priority tier", int((scored["tier"] == "High").sum())),
    ]
    rows = []
    previous = total
    for i, (stage, count) in enumerate(stages):
        rows.append(
            {
                "stage": stage,
                "variants_retained": count,
                "percent_of_input": round(100.0 * count / total, 1) if total else 0.0,
                "excluded_at_this_stage": 0 if i == 0 else previous - count,
            }
        )
        previous = count
    return pd.DataFrame(rows)


def tool_availability(scored: pd.DataFrame) -> pd.DataFrame:
    """Per-tool counts of each vote, for the report's transparency table."""
    rows = []
    for rule in TOOL_RULES:
        series = scored[f"{rule.key}_vote"]
        rows.append(
            {
                "tool": rule.label,
                "weight": rule.weight,
                "damaging": int((series == DAMAGING).sum()),
                "supporting_benign": int((series == SUPPORTING).sum()),
                "neutral": int((series == NEUTRAL).sum()),
                "missing": int((series == MISSING).sum()),
            }
        )
    return pd.DataFrame(rows)
