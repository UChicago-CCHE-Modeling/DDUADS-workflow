
# DDUADS-workflow

## Project summary
Minimal workflow for the analyses in the paper - Uncertainty Aware Decision Support with Computationally Expensive Simulation Models: A Case Study of HIV Intervention Scenarios

## Repository layout
- [scripts/](scripts/)
  - [01-causal.R](scripts/01-causal.R)
  - [02-morris.R](scripts/02-morris.R)
  - [03-calibration.py](scripts/03-calibration.py)
  - [04-surrogate.R](scripts/04-surrogate.R)
- [data/](data/)
  - [posterior_samples_100.csv](data/posterior_samples_100.csv)
- [results/](results/)
  - [predicted_incidence_heatmap_with_uncertainty_wsc.png](results/predicted_incidence_heatmap_with_uncertainty_wsc.png)
- [docs/](docs/)
- [README.md](README.md)

## High-level overview of each script
- scripts/01-causal.R
  - Purpose: run the main causal estimation pipeline.
  - Inputs: processed dataset(s) from data/.
  - Outputs: causal effect estimates.

- scripts/02-morris.R
  - Purpose: perform Morris global sensitivity analysis.
  - Inputs: model specification or parameter ranges, and simulated dataset(s) from data/.
  - Outputs: Morris sensitivity indices, summary table, sensitivity plots.

- scripts/03-calibration.py
  - Purpose: calibrate and generate calibration plots.
  - Outputs: calibration results, checkpoints.

- scripts/04-surrogate.R
  - Purpose: surrogate model building for what-if scenarios.
  - Inputs: processed simulated dataset(s) from data/.
  - Outputs: surrogate predictions, plots.
