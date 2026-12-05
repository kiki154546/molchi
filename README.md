# Molchi 🍡

**Every molecule is a mochi — round on the outside, completely different inside.
Molchi bites in and tells you what's in the filling.**

An AI drug discovery agent for [DeepSeek Harness](https://github.com/deepseek-ai):
assess a batch of molecules, get an auditable report, and know exactly what the
system cannot tell you.

[中文](README.zh.md) · [Install](bundle/README.md) · [Details](docs/DETAIL.md) · [Example report](examples/report_demo.md)

![How Molchi works](docs/workflow.svg)

---

## What it is

A **general-purpose molecular assessment agent** that runs natively inside DeepSeek Harness.
You ask in natural language; it answers by orchestrating 14 real computational tools over MCP,
and every number it reports is traceable to a tool call.

```
"Assess these 20 candidates for oral developability"
        ↓
identity check → ADMET → route tiers → hard constraints
        ↓
a report with evidence chains and an explicit limitations section
```

It does **not** generate molecules, perform docking, or predict efficacy.

## Why another AIDD tool

Most AI drug discovery work optimizes prediction accuracy on benchmark datasets and stops there.
The part that actually blocks deployment is different:

1. **Numbers you cannot trust silently.** A model reports logP = 4.2 and nobody knows it was
   extrapolating outside its applicability domain.
2. **Rules that everyone quotes and nobody validates.** Lipinski's 1997 thresholds are still
   applied to 2026 chemistry. We measured them against 3,417 marketed drugs across four approval
   eras and recalibrated.
3. **Scores that make decisions for you.** A single composite score hides the trade-off. We report
   **labels**, not verdicts.

This project takes the opposite stance: **calibrate against reality, report uncertainty, and
refuse to decide for the user.**

### What that looks like in practice

Every structural alert carries its measured validation numbers. Rules that failed are demoted:

| Rule | Sensitivity | Specificity | MCC |
|---|---|---|---|
| Hepatotoxicity alert | 0.169 | 0.975 | 0.244 |
| hERG three-feature | 0.275 | — | — |
| Mutagenicity alert | 0.349 | 0.894 | 0.283 |
| CYP2C9 | 0.021 | — | **−0.058** |

The hepatotoxicity rule misses **5 of 5** notorious hepatotoxic withdrawals
(troglitazone, bromfenac, ximelagatran, lumiracoxib, sitaxentan). The tool reports that number
next to the alert, and the skill forbids using alerts to exclude compounds.

### Two methodological findings

- **Random splits inflate ADMET AUC by 0.08–0.23.** Temporal holdout on identical models:
  DILI 0.840 vs 0.988 random; CYP3A4 0.714 vs 0.943.
- **TDC's DILI labels are from the 1980s.** Median approval year 1980, latest 2009, zero after
  2010. Any "modern" ADMET model trained on TDC is a 1980s-chemistry model — including ours.

## Capabilities

| Capability | Tool |
|---|---|
| Identity verification, canonical SMILES, InChIKey | `standardize_molecules` |
| Descriptors, drug-likeness, PAINS | `calc_descriptors`, `check_druglike`, `filter_pains` |
| ADMET rule engine (with validation) | `predict_admet`, `assess_molecules` |
| Four-route tiering + **absolute hard constraints** | `assess_for_route` |
| Manufacturing barrier (synthesis/chirality/formulation/scale-up) | `assess_capability` |
| Market positioning against era-matched approved drugs | `position_vs_market` |
| Target-specific activity regression with conformal intervals + applicability domain | `predict_activity` |
| Availability lookup | `check_availability` |
| **Vertical: herb lookup** | `lookup_herb` |
| **Vertical: natural product space positioning** | `natural_product_context` |

**12 general tools + 2 vertical extensions.** The vertical layer exists because natural product
research is where unreliable data is the norm — and that is exactly the condition the general
tools were designed to survive. See [Vertical extensions](#vertical-extensions).

## Quick start

```bash
git clone <repo-url> D:/molchi
cd D:/molchi
powershell -ExecutionPolicy Bypass -File bundle/install.ps1
dsh plugin install D:/molchi/bundle
dsh plugin enable dsh-molchi
```

Restart DSH and ask: *"assess these molecules: CCO, c1ccccc1"*.

Manual install and troubleshooting: [bundle/README.md](bundle/README.md).

## What it cannot do

Read this before trusting any output.

- **No activity data.** It assesses developability, not efficacy.
- **The toxicity layer is weak** — see the table above. Never use alerts to exclude compounds.
- **Predictions outside the applicability domain are flagged, not silently returned** — but a
  flagged prediction is still unreliable.
- **No docking, no generation, no wet-lab loop.**
- **The DILI model is trained on 1980s drugs.** Its saturation on modern chemical space is
  documented, not fixed.

## Design principles

1. **Every number is traceable** — from a tool call, never from model memory
2. **Labels, not verdicts** — "oral tier A, blocked by a permeability hard limit", not "good drug"
3. **State what is unknown** — every report carries its own limits
4. **Reproducible** — `python run_all.py` verifies the environment and published numbers

## Vertical extensions

The two natural-product tools are an **optional vertical layer**, not the core:

- `lookup_herb` — 703 herbs from SymMap 2.0
- `natural_product_context` — similarity against 9,919 natural products, with constituent quality screening

Why natural products? Because the domain exposes failure modes that synthetic-chemistry
benchmarks hide: unreliable literature-derived constituent lists, scaffolds far outside model
applicability domains, and near-total absence of labeled activity data. A tool that survives
there is more trustworthy elsewhere.

The screener does real work — in the demo it caught **rhodamine (Rhodamine B, a synthetic dye)**
mis-listed as a Rhodiola constituent, using two independent signals (low natural-product
similarity + counter-ion detected).

Here is the actual generated report:

![Report preview](docs/report_preview.png)

## Architecture

```
DSH (DeepSeek Harness)
 └── bundle: dsh-molchi                ← one-command install
      ├── cordis.patch.yml  → mounts the official MCP client
      └── skills/           → general + vertical behaviour guides
                                    │
                    MCP server (server.py, 14 tools)
                                    │
        ┌────────────┬──────────────┼──────────────┐
     admet.py    profiles.py    models.py      npdata.py
     rules       route tiers    models         vertical data
```

## Data sources

| Data | Source | License |
|---|---|---|
| Marketed drug reference | [ChEMBL](https://www.ebi.ac.uk/chembl/) | CC BY-SA 3.0 |
| Rule validation labels | [TDC](https://tdcommons.ai/) | MIT |
| Structure resolution | [PubChem](https://pubchem.ncbi.nlm.nih.gov/) | public domain |
| Herbs, natural products *(vertical)* | [SymMap 2.0](http://www.symmap.org) | free for academic use |

**Third-party data is not redistributed here.** `python fetch_np_data.py` downloads it.

## Status

Early but honest. The assessment pipeline works and is calibrated against real data; the DSH
plugin installs and registers all 14 tools. Missing: real users, wet-lab validation, docking,
generation.

[![M8ven Score](https://m8ven.ai/badge/mcp/kiki154546-molchi-74wn7z?v=3d43852d5602959a487b67d0a7a74b52)](https://m8ven.ai/mcp/kiki154546-molchi-74wn7z?s=readme)

## License

Code: MIT. Data: belongs to its sources — see [LICENSE](LICENSE).
