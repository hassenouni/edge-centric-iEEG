# Edge-centric iEEG

Companion code for the manuscript **Edge-centric organization of functional brain networks in preictal high-connectivity states**.

Hassen Ouni and Lotfi Saidi.

## Overview

This project investigates influential functional connections during preictal high-connectivity states (HCSs) using intracranial EEG (iEEG). It includes computational components for functional connectivity, graph centrality, network-state characterization and retrospective discrimination, alongside scripts and derived inputs for manuscript figures.

## Repository structure

- `preprocessing.py`, `connectivity.py`, `nodal.py`, `hcs.py`, `edge_centrality.py`, `anatomy.py`, `statistics.py` and `classification.py`: computational components.
- `run_pipeline.py`: reference analysis runner (see the limitations below).
- `figure_reproduction/`: figure-generation script, derived Excel and CSV inputs, and further notes on the source data and outstanding checks.
- `tests/`: numerical tests for the computational components.
- `raw/README.md`: notes on obtaining raw recordings; recordings are not included.
- `.github/workflows/`: GitHub Actions configuration.

## Installation

Python 3.12 is recommended.

```bash
git clone https://github.com/hassenouni/edge-centric-ieeg.git
cd edge-centric-ieeg
python -m venv .venv
```

Activate the environment with `source .venv/bin/activate` on Linux/macOS or `.venv\Scripts\Activate.ps1` in PowerShell, then install dependencies:

```bash
pip install -r requirements.txt
```

## Figure reproduction

The figure script uses the derived Excel and CSV inputs in `figure_reproduction/data/`. It produces manuscript-style figures and an audit; it does not reproduce the full analysis from raw iEEG. The script supports `--figure 2`, `3`, `4`, `5`, `6`, or `all`, and PNG, PDF and SVG output.

```bash
python figure_reproduction/reproduce_manuscript_figures.py --figure 3 --out figures --dpi 100 --formats png
```

The default is to generate all figures at 600 dpi in PNG, PDF and SVG under `figure_reproduction/figures_manuscript_style/`. **Figure 2 currently requires attention:** the script expects `figure_reproduction/data/Figure_2A_Data_Fixed.xlsx`, while the repository contains `Figure_2A.xlsx`. Verify the workbook before supplying it under the expected name. Consequently, the default `--figure all` command cannot complete with the current checkout.

| Figure | Content |
| --- | --- |
| 2A?2B | Centrality entropy and high-connectivity states |
| 3 | SOZ-by-state nodal interaction |
| 4 | Intermodular organization of influential edges |
| 5 | Edge-centrality specificity and SOZ enrichment |
| 6 | Incremental discrimination and robustness |

See [figure_reproduction/README.md](figure_reproduction/README.md) for the source descriptions and scientific checks. Its quick-start commands refer to `reproduce.py`, which is not present in this checkout; use the script name above.

## Computational workflow and current limitations

The reference workflow covers preprocessing, functional network reconstruction, state identification, edge centrality, SOZ enrichment and leave-one-patient-out evaluation. Raw recordings, contact annotations and the original analysis scripts are not included.

The repository currently places the Python modules at its root, but `run_pipeline.py` and `tests/test_modules.py` import them from a `src` package that is not present. The runner also references configuration and documentation files that are absent from this checkout. The full pipeline and its numerical tests therefore require the missing package layout, configuration and inputs before they can run. The GitHub Actions workflow likewise references a figure script named `reproduce.py` that is not present.

The figures are based on supplied derived data and reported summaries. They are not independent verification of the complete experiment. Consult the figure README for discrepancies and author checks before interpreting or reusing the outputs.

## Citation

If you use this repository, please cite the accompanying manuscript:

Ouni, H., & Saidi, L. *Edge-centric organization of functional brain networks in preictal high-connectivity states.*

## Keywords

Intracranial EEG ? Epilepsy ? Functional connectivity ? Edge centrality ? High-connectivity states ? Network neuroscience
