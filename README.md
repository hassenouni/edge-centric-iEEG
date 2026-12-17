# Edge-centric iEEG

Python modules for investigating functional brain networks derived from intracranial electroencephalography (iEEG), with a particular focus on influential connections during preictal high-connectivity states (HCSs).

This repository accompanies the manuscript *Edge-centric organization of functional brain networks in preictal high-connectivity states* by Hassen Ouni and Lotfi Saidi.

It provides computational tools for functional network reconstruction, nodal and edge centrality analysis, network-state identification, anatomical characterization, statistical analysis, and retrospective preictal-versus-control discrimination.

## Scientific scope

Node-based analyses characterize the relative importance of individual recording contacts, whereas edge-centric analyses examine functional connections between contacts and their organization within the network.

Integrating these complementary perspectives enables the investigation of influential connections during HCSs, their relationship with the seizure onset zone (SOZ), and their contribution to network characterization beyond state occupancy, nodal centrality entropy, and mean connectivity.

The analytical framework encompasses:

- Functional brain network reconstruction from iEEG recordings.
- Nodal centrality and network entropy characterization.
- Identification of high-connectivity states.
- Edge-centric characterization of functional network organization.
- Anatomical characterization of influential connections.
- Analysis of SOZ-related connectivity.
- Within-module and cross-module connectivity analysis.
- Patient-level statistical comparisons.
- Retrospective preictal-versus-control discrimination.

## Repository structure

| Module | Main functionality |
|---|---|
| preprocessing.py | Signal resampling, detrending, configurable filtering, montage selection, temporal windowing, and variance-based artifact screening. |
| connectivity.py | Construction of weighted, undirected functional networks using absolute Pearson correlations and computation of mean connectivity. |
| nodal.py | Nodal eigenvector centrality and sliding-window entropy estimation based on regularized covariance. |
| hcs.py | Calibration-based standardization, K-means clustering, identification of high-connectivity states, and temporal aggregation. |
| edge_centrality.py | Nearest-neighbor (NN), eigenvector (EV), closeness (CL), and betweenness (BT) edge descriptors, together with top-ranked edge selection. |
| anatomy.py | SOZ-related nodal contrasts, SOZ-linked edge fractions, anatomical module characterization, reference proportions, and permutation-based comparisons. |
| statistics.py | Paired statistical comparisons, confidence intervals, standardized effect sizes, Holm correction, and linear residualization. |
| classification.py | Logistic-regression models, leave-one-patient-out evaluation, ROC analysis, AUC estimation, and patient-level bootstrap comparisons. |

## Installation

Clone the repository:

`git clone https://github.com/hassenouni/edge-centric-iEEG.git`

Navigate to the repository directory:

`cd edge-centric-iEEG`

Create a Python virtual environment:

`python -m venv .venv`

Activate the virtual environment on Linux or macOS:

`source .venv/bin/activate`

On Windows PowerShell:

`.venv\Scripts\Activate.ps1`

Install the required dependencies:

`python -m pip install -r requirements.txt`

## Analytical workflow

The repository follows a modular analytical workflow:

1. **iEEG preprocessing:** Signal preparation, filtering, temporal segmentation, and artifact screening.
2. **Functional connectivity:** Construction of weighted functional brain networks.
3. **Nodal characterization:** Estimation of nodal eigenvector centrality and network entropy.
4. **Network-state identification:** Calibration-based clustering and identification of HCSs.
5. **Edge-centric characterization:** Computation of edge centrality descriptors and identification of influential functional connections.
6. **Anatomical analysis:** Characterization of SOZ-related connections and their distribution across anatomical modules.
7. **Statistical analysis:** Patient-level comparisons, effect-size estimation, covariate adjustment, and multiple-comparison correction.
8. **Retrospective classification:** Evaluation of baseline and edge-augmented feature sets using leave-one-patient-out validation.

## Working with the modules

The Python modules can be imported directly from the repository directory and integrated into customized iEEG analysis workflows.

The analytical framework accepts recording-specific inputs, including:

- Multichannel iEEG signal arrays.
- Sampling frequencies and preprocessing parameters.
- Calibration masks and temporal intervals.
- Recording contact annotations.
- Seizure onset zone labels.
- Anatomical module assignments.
- Patient-level preictal and control features.

SOZ and anatomical annotations are aligned with the retained recording contacts. Shortest-path edge centrality calculations operate on connected functional networks.

The classification framework uses matched preictal and control observations at the patient level, following the feature definitions specified in the classification module.

## Research applications

The repository supports research on:

- Functional brain network dynamics in epilepsy.
- Preictal network reorganization.
- High-connectivity state characterization.
- Edge-centric functional network topology.
- Anatomical organization of influential connections.
- Seizure onset zone involvement in functional connectivity.
- Network-based biomarkers and retrospective preictal discrimination.

## Associated manuscript

*Edge-centric organization of functional brain networks in preictal high-connectivity states*

**Authors:** Hassen Ouni and Lotfi Saidi.

## Citation

When using this repository in scientific research, please cite the associated manuscript and reference the source code:

https://github.com/hassenouni/edge-centric-iEEG