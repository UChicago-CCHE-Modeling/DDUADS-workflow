# Uncertainty-Aware Decision Support with Computationally Expensive Simulation Models

Companion code and data for the paper

> **Uncertainty Aware Decision Support with Computationally Expensive Simulation
> Models: A Case Study of HIV Intervention Scenarios**
> To be presented at the *Winter Simulation Conference (WSC) 2026*.
> Preprint: [medRxiv (PDF)](https://www.medrxiv.org/content/10.64898/2026.04.15.26350970v1.full.pdf)

The repository reproduces the analysis workflow and figures of the paper. An
expensive agent-based HIV epidemic model is screened for influential inputs,
calibrated to observed prevalence, and emulated by a Gaussian-process surrogate
that propagates calibration uncertainty into predictions under ART and PrEP
funding-reduction scenarios.

## Workflow

The analysis runs in three stages. Each stage has its own directory with
`data/`, `script/` and `output/` folders and a README with full details.

| Stage | Directory | What it does | Tools |
|-------|-----------|--------------|-------|
| 1 | [`01_morris_screening/`](01_morris_screening/) | Morris elementary-effects screening of 21 model parameters against 4 incidence/prevalence outcomes | R (`sensitivity`) |
| 2 | [`02_calibration/`](02_calibration/) | Simulation-based inference (neural posterior estimation) of 5 parameters against observed HIV prevalence | Python (`sbi`), R |
| 3 | [`03_intervention_scenario_surrogate/`](03_intervention_scenario_surrogate/) | SVD + heteroscedastic GP surrogate of post-intervention trajectories over (ART, PrEP) reductions, one per calibrated checkpoint, combined into a composite surrogate | R (`hetGP`) |

The stages are linked through data: the 100 posterior draws from stage 2 are the
calibrated checkpoints from which the stage 3 intervention simulations start.
All simulation outputs needed to run each stage are included, so the stages can
be run independently.

## Reproducing the results

Run every script with its own `script/` folder as the working directory:

```sh
# Stage 1
cd 01_morris_screening/script && Rscript morris.R

# Stage 2
cd 02_calibration/script
python calibration.py          # optional: seeded re-run of the SBI calibration
Rscript calibration_plot.R     # paper figure

# Stage 3
cd 03_intervention_scenario_surrogate/script
Rscript surrogate.R            # fit the surrogates (~1 min)
Rscript surrogate_plots.R      # paper figures
```

Figures are written to each stage's `output/` folder.

### Reproducibility notes
- The original stage 2 posterior was produced by an unseeded run. Its draws are
  shipped in `02_calibration/data/` and used for the figure and for the
  downstream simulations; `calibration.py` repeats the procedure with a fixed
  seed and gives a close but not identical posterior.
- Surrogate predictions are Monte Carlo draws, so numbers in the stage 3 figures
  can differ from the paper in the second decimal place.

## Requirements

- **R** (developed with 4.6) with `data.table`, `dplyr`, `ggplot2`,
  `sensitivity`, `hetGP`, `patchwork`, `GGally`, `MASS`, `scico`, `png`,
  `rlang`, `scales`.
- **Python** (developed with 3.12) with `torch`, `sbi` (developed with 0.25),
  `pandas`, `numpy`. Needed only to re-run `calibration.py`.

## Repository layout

```
01_morris_screening/                 stage 1: sensitivity screening
02_calibration/                      stage 2: SBI calibration
03_intervention_scenario_surrogate/  stage 3: GP surrogate and scenario analysis
```
