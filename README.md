# Missense Variant Prioritization Toolkit

A transparent, reproducible toolkit for prioritising missense variants for
follow-up from *in silico* evidence — SIFT, PolyPhen-2, CADD, PROVEAN,
MutPred2, AlphaMissense, sequence conservation, and predicted stability
change — instead of eyeballing a spreadsheet of tool outputs.

**Author:** Moaaz M. Saadaldin
([ORCID 0000-0002-0491-661X](https://orcid.org/0000-0002-0491-661X))

> **What this is and is not.** This toolkit produces a *prioritisation* for
> follow-up (for example, which uncharacterised variants to examine first in
> structural, literature, or functional work). It is **not** a clinical
> pathogenicity classification, **not** an ACMG/AMP interpretation, and not a
> substitute for population-frequency, segregation, or functional data.

## Why

In silico missense-variant studies typically run the same panel of predictors
for every candidate variant and then combine the results by hand. That step is
where reproducibility is usually lost: thresholds go unstated, missing tool
outputs are quietly treated as reassuring, and intermediate ("possibly
damaging", "ambiguous") results are forced into a yes/no vote. This toolkit
makes that combination step explicit, testable, and identical every time:

- **Every threshold is documented** (table below) and covered by unit tests.
- **Missing evidence is never treated as benign.** A tool that was not run
  does not vote. Variants with fewer than three *decisive* tools are labelled
  `Insufficient evidence`, however damaging their available scores look.
- **Neutral zones are respected.** Intermediate PolyPhen-2, CADD,
  AlphaMissense, conservation, and stability results count as evidence
  present but cast no decisive vote.
- **Outputs are publication-ready**: a ranked CSV with a per-tool vote for
  every variant, a prioritisation-funnel summary, a self-contained HTML
  report, and SVG figures.

## Features

- Weighted consensus score (0–1): the weighted share of decisive votes that
  are damaging. Conservation and stability carry half weight because they are
  supportive context, not pathogenicity predictors.
- Four tiers: **High**, **Moderate**, **Low**, **Insufficient evidence**.
- Deterministic ranking (tier → consensus score → damaging votes → evidence
  present → variant ID).
- Prioritisation funnel: how many variants are retained at each stage, and
  how many were excluded there.
- Command-line interface (`mvpt`) and a Streamlit web app.
- Core dependencies only: pandas, NumPy, Matplotlib. Streamlit is needed only
  for the web app.

## Installation

```bash
git clone https://github.com/MoaazYousif/missense-variant-prioritization-toolkit.git
cd missense-variant-prioritization-toolkit
pip install -e .          # core package + mvpt command
pip install -e ".[app]"   # additionally installs Streamlit for the web app
```

Requires Python 3.10 or newer.

## Quickstart

### Command line

Run the bundled synthetic example (invented `DEMOGENE` variants, included only
to demonstrate the format and outputs):

```bash
mvpt prioritize --input examples/synthetic_variants.csv --outdir results
```

or, without installing:

```bash
python -m missense_variant_toolkit prioritize \
    --input examples/synthetic_variants.csv --outdir results
```

This writes:

| Output | Contents |
|---|---|
| `results/ranked_variants.csv` | All input columns plus per-tool votes, consensus score, tier, and rank |
| `results/funnel.csv` | Variants retained/excluded at each funnel stage |
| `results/report.html` | Self-contained report with tables, thresholds, and figures |
| `results/figures/tier_counts.svg` | Variants per tier |
| `results/figures/consensus_vs_evidence.svg` | Consensus score vs. number of decisive tools |
| `results/figures/funnel.svg` | Prioritisation funnel |

Pre-generated outputs for the synthetic example are in
[`examples/example_output/`](examples/example_output/).

On the 12 synthetic demo variants the funnel is: 12 input → 11 with at least
one evidence source → 10 with at least three decisive tools → 8 in the
Moderate/High tiers → 4 High priority. One demo variant has no evidence at
all and one has only two (damaging) tools; both are reported as
`Insufficient evidence` rather than ranked as benign or high priority.

### Web app

```bash
streamlit run app.py
```

Upload your own CSV, or explore the synthetic demo data. Ranked results, the
funnel, and the figures can be downloaded from the app.

### Python API

```python
import pandas as pd
from missense_variant_toolkit import score_variants, funnel_summary

df = pd.read_csv("my_variants.csv")
ranked = score_variants(df)
print(ranked[["rank", "variant_id", "tier", "consensus_score"]])
print(funnel_summary(ranked))
```

## Input format

One row per variant. Three columns are required; every evidence column is
optional, and blank cells mean "this tool was not run for this variant".

| Column | Required | Description |
|---|---|---|
| `variant_id` | Yes | Unique identifier (e.g. an rsID or your own label) |
| `gene` | Yes | Gene symbol |
| `protein_change` | Yes | Protein change, e.g. `p.Ala100Val` |
| `sift_score` | No | SIFT score, 0–1 (lower = less tolerated) |
| `polyphen2_score` | No | PolyPhen-2 score, 0–1 |
| `polyphen2_class` | No | `probably_damaging`, `possibly_damaging`, or `benign` (used if no score) |
| `cadd_phred` | No | CADD PHRED score |
| `provean_score` | No | PROVEAN score (more negative = more damaging) |
| `mutpred2_score` | No | MutPred2 score, 0–1 |
| `alphamissense_score` | No | AlphaMissense score, 0–1 |
| `conservation_score` | No | Normalised conservation, 0–1 (1 = fully conserved) |
| `consurf_score` | No | ConSurf grade, 1–9 (used if no normalised score) |
| `stability_ddg` | No | Predicted ΔΔG in kcal/mol; **positive = destabilising** in this toolkit's convention — check and harmonise the sign of your source tool, as conventions differ |

Extra columns are preserved in the ranked output, so annotations such as
genomic coordinates, domain, or allele frequency can travel with the results.
The toolkit does not run the predictor tools for you; you supply their outputs
in this schema. That separation is deliberate: tool versions, transcripts,
and run settings remain under your control and should be recorded in your own
methods.

## Methods

Each evidence source casts one of four votes — `damaging`,
`supporting_benign`, `neutral`, or `missing` — using these thresholds:

| Tool | Weight | Damaging vote | Supporting-benign vote | Neutral zone |
|---|---|---|---|---|
| SIFT | 1.0 | score ≤ 0.05 | score > 0.05 | — |
| PolyPhen-2 | 1.0 | score ≥ 0.85 or `probably_damaging` | score < 0.15 or `benign` | 0.15–0.85 (`possibly_damaging`) |
| CADD | 1.0 | PHRED ≥ 20 | PHRED < 10 | PHRED 10–20 |
| PROVEAN | 1.0 | score ≤ −2.5 | score > −2.5 | — |
| MutPred2 | 1.0 | score ≥ 0.5 | score < 0.5 | — |
| AlphaMissense | 1.0 | score ≥ 0.564 (likely pathogenic) | score ≤ 0.34 (likely benign) | 0.34–0.564 (ambiguous) |
| Conservation | 0.5 | normalised ≥ 0.8, or ConSurf grade ≥ 7 | normalised ≤ 0.3, or ConSurf grade ≤ 3 | intermediate |
| Stability (ΔΔG) | 0.5 | ΔΔG ≥ +1.0 kcal/mol | ΔΔG ≤ −1.0 kcal/mol | −1.0 to +1.0 |

- **Consensus score** = weighted damaging votes ÷ weighted decisive
  (damaging + supporting) votes. It is undefined (`NaN`) when no tool was
  decisive.
- **Evidence coverage** = weighted decisive evidence ÷ maximum possible
  weight (7.0), so a score based on three tools is visibly distinguished
  from one based on eight.
- **Tiers:** `Insufficient evidence` if fewer than three tools were decisive;
  otherwise **High** if consensus ≥ 0.75 with at least four decisive tools,
  **Moderate** if consensus ≥ 0.50, else **Low**. Requiring four decisive
  tools for High prevents 3/3 agreement from being presented with the same
  confidence as 7/8 agreement.
- **Funnel:** input → ≥1 evidence source → ≥3 decisive tools →
  Moderate/High → High, with exclusions counted at each stage.

### Caveats

- The predictors are **not independent**: several use conservation and
  related features, so agreement among them is weaker evidence than the vote
  count suggests. The consensus score is a ranking aid, not a probability of
  pathogenicity.
- Thresholds follow common conventions for each tool (for example the
  AlphaMissense likely-benign/likely-pathogenic cutoffs and the PROVEAN −2.5
  cutoff), but they are conventions, not biological truths. Report them —
  the HTML report lists them for exactly this reason — and consider
  sensitivity analyses if a conclusion depends on a borderline score.
- A high tier means "look at this variant first", nothing more. Absence of a
  variant from a database, or unanimous damaging predictions, does not
  establish pathogenicity.

## Project structure

```text
missense-variant-prioritization-toolkit/
├── missense_variant_toolkit/
│   ├── scoring.py      # thresholds, votes, consensus score, tiers, funnel
│   ├── report.py       # SVG figures and HTML report
│   └── cli.py          # mvpt command-line interface
├── app.py              # Streamlit web app
├── examples/
│   ├── synthetic_variants.csv   # clearly synthetic demo input
│   └── example_output/          # outputs generated from the demo input
├── tests/              # unit and CLI smoke tests
├── pyproject.toml
├── CITATION.cff
└── LICENSE
```

## Tests

```bash
pip install -e ".[dev]"
python -m pytest -q
```

The tests cover every tool's threshold boundaries, missing and neutral
evidence handling, tier assignment, half-weighting, ranking order, funnel
counts, input validation, and an end-to-end CLI run on the synthetic example.
They also run under `python -m unittest discover -s tests` without pytest.

## Citation

If this toolkit contributes to your work, please cite it using the metadata in
[`CITATION.cff`](CITATION.cff):

> Saadaldin, M. M. (2026). *Missense Variant Prioritization Toolkit*
> (version 0.1.0). ORCID: 0000-0002-0491-661X.

Please also cite the original predictor tools (SIFT, PolyPhen-2, CADD,
PROVEAN, MutPred2, AlphaMissense, ConSurf) whose outputs you analyse.

## License

MIT — see [`LICENSE`](LICENSE).
