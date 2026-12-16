# Structure

- `config/data_manifest.csv`: all 15 manuscript Table 1 recording IDs, source, implanted/reported contacts, and study subsets.
- `config/parameters.json`: documented settings and implementation choices.
- `src/`: preprocessing, adjacency, nodal centrality and entropy, clustering, edge centralities, SOZ/module enrichment, conditional permutation tests, paired statistics, LOPO and bootstrap.
- `run_pipeline.py`: end-to-end reference workflow for standardized local inputs. Checks inputs and the methods configuration before execution.
- `tests/`: numerical unit tests with artificial graphs and arrays.
- `figure_reproduction/`: figure-generation workflow for derived inputs; PNG 600 dpi, PDF, SVG and audit.

## Installation

```bash
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
python -m unittest discover -s tests -v
python run_pipeline.py --validate-only
