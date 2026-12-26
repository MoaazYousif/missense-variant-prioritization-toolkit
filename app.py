"""Streamlit app for the missense-variant prioritisation toolkit.

Run with:
    streamlit run app.py
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import streamlit as st

from missense_variant_toolkit.report import (
    figure_consensus_vs_evidence,
    figure_funnel,
    figure_tier_counts,
)
from missense_variant_toolkit.scoring import (
    TOOL_RULES,
    funnel_summary,
    score_variants,
    tool_availability,
)

EXAMPLE = Path(__file__).parent / "examples" / "synthetic_variants.csv"

st.set_page_config(page_title="Missense Variant Prioritisation", layout="wide")
st.title("Missense Variant Prioritisation Toolkit")
st.caption(
    "Transparent consensus scoring of in silico evidence for follow-up "
    "prioritisation. This is not a clinical pathogenicity classification "
    "and not an ACMG/AMP interpretation. Missing evidence is never treated "
    "as benign evidence."
)

uploaded = st.file_uploader(
    "Upload a variant-evidence CSV (see README for the schema)", type="csv"
)
use_example = st.checkbox(
    "Use the bundled synthetic demo data instead", value=uploaded is None
)

df = None
if uploaded is not None and not use_example:
    df = pd.read_csv(uploaded)
elif use_example and EXAMPLE.is_file():
    df = pd.read_csv(EXAMPLE)
    st.info(
        "Showing clearly synthetic demo variants (DEMOGENE1-6). "
        "These are invented for demonstration and carry no biological meaning."
    )

if df is not None:
    try:
        scored = score_variants(df)
    except ValueError as exc:
        st.error(str(exc))
        st.stop()
    funnel = funnel_summary(scored)

    tiers = scored["tier"].value_counts()
    cols = st.columns(4)
    for col, tier in zip(
        cols, ["High", "Moderate", "Low", "Insufficient evidence"]
    ):
        col.metric(tier, int(tiers.get(tier, 0)))

    st.subheader("Ranked variants")
    st.dataframe(scored, use_container_width=True)
    st.download_button(
        "Download ranked variants (CSV)",
        scored.to_csv(index=False).encode("utf-8"),
        file_name="ranked_variants.csv",
        mime="text/csv",
    )

    st.subheader("Prioritisation funnel")
    st.dataframe(funnel, use_container_width=True)
    st.download_button(
        "Download funnel summary (CSV)",
        funnel.to_csv(index=False).encode("utf-8"),
        file_name="funnel.csv",
        mime="text/csv",
    )

    st.subheader("Evidence availability by tool")
    st.dataframe(tool_availability(scored), use_container_width=True)

    st.subheader("Figures")
    import tempfile

    with tempfile.TemporaryDirectory() as tmp:
        tmpdir = Path(tmp)
        for maker, args, name in (
            (figure_tier_counts, (scored,), "tier_counts.svg"),
            (figure_consensus_vs_evidence, (scored,), "consensus_vs_evidence.svg"),
            (figure_funnel, (funnel,), "funnel.svg"),
        ):
            path = maker(*args, tmpdir / name)
            st.image(str(path))
            st.download_button(
                f"Download {name}",
                path.read_bytes(),
                file_name=name,
                mime="image/svg+xml",
                key=name,
            )

with st.expander("Thresholds and weights used"):
    st.dataframe(
        pd.DataFrame(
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
        ),
        use_container_width=True,
    )
    st.write(
        "Variants with fewer than three decisive tools are labelled "
        "Insufficient evidence. High requires a consensus score of at least "
        "0.75 with at least four decisive tools; Moderate requires at least "
        "0.50; otherwise Low."
    )
