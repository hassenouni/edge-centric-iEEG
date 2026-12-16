# Reproducible figure generation — Edge-centric preictal network analysis

**Scope:** reproduction of figures from provided derived Excel data and numerical tables in the final manuscript, not an end-to-end recreation of iEEG preprocessing, clustering, centrality estimation, permutation generation or classifier training. The source exports are preserved without adjusting observations to match a target effect. This is a private review draft, pending the author checks below.

## Quick start

Tested with Python 3.12-compatible pinned dependencies. On Linux/macOS:

```bash
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
python reproduce.py
python test_reproduce.py
```

On Windows PowerShell, activate with `.venv\Scripts\Activate.ps1`. The default command generates PNG at 600 dpi, SVG and PDF in `figures/`, plus `audit.json`. For a quick smoke test: `python reproduce.py --out trial --dpi 100 --formats png`. GitHub Actions runs this same smoke test.

## Input sources and analysis choices

| Figure | Source | Operation |
|---|---|---|
| 2A | Figure_2A_Data_Fixed.xlsx; table2_contrasts.csv | Recalculate HCS probabilities from valid-window counts; patient-balanced temporal means and pointwise t-based 95% CIs; P1 matrices and profiles; Pearson correlation from Table 2. |
| 2B | Same | Cohort trajectories and observed between-patient contrasts; no artificial temporal samples. |
| 3 | table3_interactions.csv | Patient interactions, sample means and t CIs; panels a,b explicitly schematic. |
| 4 | table4_p1_windows.csv; table4_cohort.csv | Pool three 60-edge windows per state for P1 (symmetric category matrix repeats the same proportions); paired cross-module changes for 8 patients; panel a schematic. |
| 5 | Figure_5_Experimental.xlsx; table5_effects.csv; table5_soz.csv; table5_permutation.csv | Reconstruct undirected P1 closeness matrices with a masked diagonal, contact order by F/N/O and index, exact HCS minus non-HCS; reported effects and permutation ratios (no invented ratio CIs); recalculated effects in audit. |
| 6 | table6_models.csv; table6_sensitivity.csv | Reported AUC and paired incremental gain CIs, explanatory timeline, separate sensitivity plot. No reconstructed ROC curves. |

CSV values were transcribed programmatically from the tables of the supplied final manuscript. The two Excel workbooks are preserved as received. All patient-level CIs plotted are based on patients as the analysis unit (not on windows); violin shapes are descriptive kernel density estimates. Symbols and schematics are illustrative, not additional results. Figure 5 panel a uses six weights per network. Figure 6 panel a and the timeline are explanatory schematics.

## Required checks before submission

- **Figure 2:** stored Excel time labels are 32 points including endpoints, not exact 15-min bin centers. Plot uses ordered bins with centers -7.875 to -0.125 h based on the author-described interval; confirm original bin IDs. HCS percentages are recomputed as 100 × N_HCS/N_valid. Each patient has 32 bins per condition, and all N_valid values are 1500; confirm rejection/selection procedure. Table 2 contrasts and workbook contrasts differ slightly (see audit); correlation and violins are drawn directly from manuscript Table 2. A positive HCS contrast does not imply an increasing temporal slope; the supplied workbook shows a decreasing mean preictal trajectory. No smoothing or manual rescaling is performed.
- **Figure 5:** the effect-size summary in the final manuscript and individual contrasts in the Excel are inconsistent, especially residual EV and CL. In addition, NN individual contrasts yield original d_z = 0.4375 and residual d_z = 0.9155 (raw residual p = 0.00323), opposite to the reported attenuation; verify the column assignment from the original experiment. Panel d uses the manuscript estimates and residual intervals; audit.json separately computes d_z = mean paired contrast / sample SD, with t-test p-values. The audit's ci95 for raw contrast summaries is in contrast units, not a CI of d_z. Confirm which source is authoritative and update both manuscript and inputs, rather than forcing figures to agree.
- **Figure 5 permutations:** the methods sheet defines the statistic as a mean HCS vs non-HCS difference, whereas the reported results compare absolute HCS proportions. Panel f presents the reported point estimates only; the conditional recalculation is not a verified permutation test. Also reconcile 56.82% cohort mean versus reported 57.1% permutation observed CL. Confirm centrality normalization and raw source provenance.
- **Figure 6:** AUCs and intervals are published summary values, not independently computed from predictions. Verify chronological cohort eligibility: manuscript P1 is reported to have 48 h of pre-seizure data, so the illustrated -56 to -32 h calibration cannot automatically apply to everyone. Verify fold-specific preprocessing/calibration and provide held-out predictions, labels, patient IDs and resampling procedure for independent LOPO/ROC reproduction.
- **Scope limitation:** raw EEG, artifact masks, state assignment outputs, original analysis scripts and full classifier predictions are not included. No claim of replication of the complete experiment is made.
- **Release gate:** check the derived patient/contact data for sharing permissions, repository terms, ethics and privacy. Start with a private repository and grant reviewer access using the journal's review procedure. Add the author-approved software/data license and citation metadata before public release; no license is imposed in this draft.

The JSON audit records computed values for the supplied exports, not independent confirmation of clinical or experimental provenance. The supplied manuscript itself is not included in this archive.

## GitHub setup

Create an empty private repository in your GitHub account. In this directory:

```bash
git init -b main
git add .
git commit -m "Add figure reproduction pipeline and derived inputs"
git remote add origin https://github.com/YOUR-ACCOUNT/edge-centric-ieeg-figures.git
git push -u origin main
```

After completing the release checks, invite reviewers through the journal-approved process. Pin a commit or a release in the submission so results can be regenerated from an exact version.
