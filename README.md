# Edge-centric iEEG

Python modules for investigating functional brain networks derived from intracranial electroencephalography (iEEG), with a focus on influential connections during preictal high-connectivity states (HCSs).

The repository relates to the manuscript *Edge-centric organization of functional brain networks in preictal high-connectivity states* by Hassen Ouni and Lotfi Saidi. It provides computational building blocks for network reconstruction, node and edge centrality, network-state characterization, anatomical summaries, and retrospective preictal-versus-control discrimination.

## Scientific scope

Node-based analyses describe the relative importance of individual recording contacts. Edge-centric analyses examine the functional connections between those contacts and their positions within the wider network. Combining these perspectives supports the study of how influential connections are distributed during HCSs, how they involve the seizure onset zone (SOZ), and what their descriptors contribute beyond state occupancy, nodal centrality entropy, and mean connectivity.

The modules support analyses of connection strength, shared-endpoint relationships, and shortest-path organization. Anatomical functions summarize SOZ-linked connections and within- and cross-module edge distributions. Statistical and classification functions support paired comparisons, adjustment for covariates, and comparisons between baseline and extended feature sets.

## Modules

| Module | Main functionality |
| --- | --- |
| `preprocessing.py` | Resampling, detrending, configurable filtering, montage selection, non-overlapping windows, and variance-based artifact screening. |
| `connectivity.py` | Weighted, undirected networks based on absolute Pearson correlations, with zero diagonal, and mean connectivity. |
| `nodal.py` | Nodal eigenvector centrality and a sliding-window entropy descriptor based on regularized covariance. |
| `hcs.py` | Calibration-based standardization and K-means state identification, selection of the state with the highest mean connectivity, and temporal aggregation. |
| `edge_centrality.py` | Edge descriptors labelled nearest-neighbor (NN), eigenvector (EV), closeness (CL), and betweenness (BT), plus deterministic selection of top-ranked edges. |
| `anatomy.py` | SOZ-by-state nodal contrasts, SOZ-linked edge fractions, anatomical module summaries, uniform-reference proportions, and permutation comparisons. |
| `statistics.py` | Paired summaries, confidence intervals, standardized effects, Holm correction, and linear residualization. |
| `classification.py` | Logistic-regression feature comparisons using leave-one-patient-out evaluation, ROC curves, AUCs, and patient-level bootstrap estimates of AUC gains. |

## Installation

Clone the repository and create a virtual environment:

```bash
git clone https://github.com/hassenouni/edge-centric-iEEG.git
cd edge-centric-iEEG
python -m venv .venv
```

Activate it with `source .venv/bin/activate` on Linux/macOS or `.venv\Scripts\Activate.ps1` in PowerShell, then install the pinned dependencies:

```bash
python -m pip install -r requirements.txt
```

Choose a Python version supported by the dependency versions in `requirements.txt`.

## Working with the modules

Modules are stored at the repository root and can be imported from scripts run in that directory. A typical analysis starts with a samples-by-contacts signal array, applies recording-specific preprocessing and artifact screening, and constructs a functional network for each retained window. Nodal descriptors can then be used to identify HCSs, while edge descriptors characterize influential connections within those states. Anatomical summaries and patient-level features provide inputs for statistical comparisons and retrospective classification.

Users supply their own recordings, sampling rates, preprocessing settings, calibration masks, time intervals, and contact annotations. SOZ and anatomical module labels must align with the retained contact order. The classification function expects one matched control/preictal pair per patient and the feature columns defined in `classification.FEATURES`.

## Distribution and implementation status

This version distributes computational modules only. Raw recordings, patient annotations, derived study data, numerical results, manuscript figures, figure-reproduction scripts, and an end-to-end analysis runner are not included. The repository alone therefore does not reproduce the complete experiment or reported findings.

Some implementation conventions remain provisional, as documented in the source, including window-length rounding and the NN and CL edge formulations. These choices require verification against the intended analysis before use in manuscript replication. Shortest-path edge calculations currently require connected networks. Retrospective discrimination outputs should be interpreted within the supplied evaluation design; they do not establish prospective seizure-forecasting performance.
