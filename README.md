## Structure
- `config/data_manifest.csv`: all 15 manuscript Table 1 recording IDs, source, implanted/reported contacts, and study subsets. Unknown fields remain blank.
- `config/parameters.json`: documented settings and provisional implementation choices. `author_confirmed` defaults to false.
- `src/`: preprocessing, adjacency, nodal centrality and entropy, clustering, edge centralities, SOZ/module enrichment, conditional permutation tests, paired statistics, LOPO and bootstrap.
- `run_pipeline.py`: end-to-end reference workflow for standardized local inputs. Refuses to run with missing inputs, and blocks an unverified methods configuration unless explicitly allowed for exploration.

- `tests/`: numerical unit tests with artificial graphs and arrays (not study results).
- `figure_reproduction/`: verified figure-generation workflow for derived inputs; PNG 600 dpi, PDF, SVG and audit.

## Installation

```bash
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
python -m unittest discover -s tests -v
python run_pipeline.py --validate-only
```

Python 3.12.16 used for local component tests. No proprietary software or credentials are included.

## Raw input contract

Acquire the actual recordings under the repositories' access/ethics/data-use terms:
- iEEG.org: https://www.ieeg.org/
- SWEC–ETHZ: http://ieeg-swez.ethz.ch/

These are the URLs stated in the manuscript, not verified download endpoints. The repository does not attempt to fetch authenticated recordings. Do not publish raw EEG or clinical identifiers without permission.

For each patient, prepare a local NumPy NPZ archive with the following **actual** data:
- `signal`: numeric 2D array (samples × original contacts, chronological).
- `sampling_hz`: scalar original rate.
- `contact_names`: one-dimensional array of unique strings in signal-column order.

The source should cover the documented intervals in a continuous recording, with sample zero offset from the selected seizure (seconds, usually negative). Concatenated files must preserve the time axis; do not concatenate across gaps without an explicit time-aware adaptation. A manifest row must specify the correct raw NPZ path, contact CSV path, first sample offset and recording-specific filter JSON (e.g. `{"type":"none"}` **only if** no filter was actually used, or a confirmed Butterworth type, cutoff_hz and order). Relative paths resolve against this repository. These settings must come from actual records, not assumptions.

For each contact CSV, fill `contact_name,retain,soz,module` with genuine retained-channel decisions (retain: 1 or 0), clinical SOZ labels (0 or 1 for SOZ analysis patients), and F/N/O labels for the anatomical module subset. Leave missing annotations blank outside the relevant subsets. For bipolar sensitivity, also supply the paired contact names, pair ID, pair-level SOZ and module annotation CSV.

## Run workflow

1. Complete the recording manifest and contact files; archive original analysis scripts if available.
2. Review every decision in `docs/METHOD_DECISIONS.md`. Validate numerical formulas against historical code including edge NN/CL, entropy scaling and regression/feature definitions.
3. Only then set `author_confirmed: true` in a copied configuration file. Do not mark verified just to bypass the guard.
4. Execute the reference implementation:

```bash
python run_pipeline.py --manifest config/data_manifest.csv --config config/parameters.json --out analysis_runs/reference
```

For exploratory implementation checks with genuine inputs but pending method verification, the explicit option `--allow-unverified-methods` marks outputs as unverified in provenance. It does not create missing data. The output directory must be new or empty.

For past-only HCS calibration, use `--past-only` with a manifest restricted to the documented eligible cohort. Run the reference model on the **same subset**. The full cohort manifest fails this check because four patients have less than 56 h of reported recording. This reproduces the historical sensitivity design (not fully prospective, since artifact rejection uses full-record statistics).

For optional sensitivity configurations, copy the JSON and change one setting (`top_k`, `top_fraction`, `window_seconds`, `montage`). Run each into a separate directory. Verify timing and feature conventions for alternative windows; they are not inferred automatically. The bipolar pairing metadata must be supplied.

## Outputs
- `run_provenance.json`: all settings, manifest SHA-256, input SHA-256 digests, review status.
- Per-patient 15-min HCS counts/entropy, cluster calibration summaries, contact ordering, pooled edge counts.
- `recomputed_results.xlsx`: subject-level contrasts, interactions, raw/residual effects, SOZ and modules, permutation draws and results, held-out LOPO predictions, computed ROC points and paired AUC gains.
- All cohort statistics are based on patients as independent units. No published effect sizes are hard-coded in the computational pipeline.

The new workflow does not silently overwrite the existing figure-data files. The new outputs have a different schema; review and reconcile them with the original manuscript before replacing the Excel/CSV figure inputs. The included figure reproducer deliberately continues to use the original inputs.

## Existing figures

```bash
cd figure_reproduction
python reproduce.py
python test_reproduce.py
```

This separate, already tested workflow recreates Figures 2A, 2B, 3, 4, 5, 6 and a sensitivity plot from manuscript tables and derived workbooks. Its audit identifies inconsistencies for author resolution.

## Computational constraints

The implementation favors transparent formulas over performance. Full duration inputs at 512 Hz and large contact counts can require several GB of RAM; repeated dense eigenproblems and weighted shortest-path calculations over hundreds of thousands of windows are computationally expensive. The reference runner is not benchmarked at cohort scale; optimize verified kernels and use chunked/parallel or HPC execution for production. Do not reduce the analyzed windows to speed up a published experiment without documenting that change. Tests do not guarantee large-record scalability.

