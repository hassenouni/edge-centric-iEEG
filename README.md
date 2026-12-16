Edge-centric iEEG
Companion code for the manuscript Edge-centric organization of functional brain networks in preictal high-connectivity states.

Overview
This project investigates the organization of influential functional connections during preictal high-connectivity states (HCSs) using intracranial EEG (iEEG). It combines functional connectivity, graph centrality, network-state characterization and retrospective discriminative analysis.

The repository provides a reference implementation of the computational workflow and scripts .
Repository structure
- src/ — signal processing, functional connectivity, centrality, HCS identification, SOZ analysis and classification.
- config/ — recording manifest and analysis parameters.
- run_pipeline.py — reference analysis workflow.
- figure_reproduction/ — derived data and figure-generation scripts.
- tests/ — numerical tests.
Installation
Python 3.12 is recommended.
git clone https://github.com/hassenouni/edge-centric-iEEG.git
cd edge-centric-iEEG
pip install -r requirements.txt
Figure reproduction
cd figure_reproduction
python reproduce.py
The figure-generation workflow uses the supplied derived Excel and CSV inputs.
Figure	Content
2A–2B	Centrality entropy and high-connectivity states
3	SOZ-by-state nodal interaction
4	Intermodular organization of influential edges
5	Edge-centrality specificity and SOZ enrichment
6	Incremental discrimination and robustness
Figures are exported in PNG (600 dpi), PDF and SVG formats.
Computational workflow
The reference pipeline is organized around iEEG preprocessing, functional network reconstruction, state identification, edge-centrality estimation, SOZ enrichment and leave-one-patient-out evaluation. See docs/ for implementation details and configuration.
Citation
