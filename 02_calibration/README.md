# 02 — Calibration

Calibrates five HIV-model parameters to an observed HIV prevalence target using
**Simulation-Based Inference (SBI)**. This is the second stage of the analysis:
it takes a Latin-hypercube (LHS) design of model simulations and learns which
parameter values are consistent with the observed prevalence. Draws from the
resulting posterior define the calibrated "checkpoints" used in stage 03.

## Method

A neural posterior estimator (`SNPE` from the `sbi` package) is trained on the
simulation set to approximate the posterior distribution of the parameters given
a summary outcome:

1. For each simulation instance, the summary statistic is the HIV prevalence in
   the final year-category.
2. Calibration parameters are normalized to `[0, 1]` and the prevalence outcome
   is z-standardized.
3. `SNPE` is trained with a uniform prior on the normalized hypercube.
4. The trained posterior is conditioned on the observed target prevalence, and
   draws are transformed back to the native parameter scale.

### Calibrated parameters
- `transmission.probability.insertive.infected`
- `prop.casual.sex.acts`
- `prop.steady.sex.acts`
- `prep.bl.use.prop.0` (identical to `prep.bl.use.prop.1` in the data)
- `transmission.probability.receptive.infected`

### Calibration target
Observed HIV prevalence of **29.49%** (`target` in `calibration.py`; drawn as
the 29.4% reference line in the figure).

## Contents

### `data/`
- **`proportion_summary.csv`**, **`parameters.csv`**, **`incidence_data.csv`** —
  the LHS training simulations. `proportion_summary.csv` has one row per
  `(instance, ycat)`; the calibration uses `mean_hiv_prevalence` in the final
  year-category. `parameters.csv` is the wide parameter table, one row per
  instance. `incidence_data.csv` is retained for provenance and not read by
  any script.
- **`posterior_samples_10000.csv`** — 10,000 draws from the posterior used in
  the paper (native scale; the header is `0,1,2,3,4`, in the order of the
  parameter list above). Read by `calibration_plot.R`.
- **`posterior_samples_100.csv`** — the 100 posterior draws at which the
  calibrated simulations below were run. These are the 100 checkpoints of
  stage 03.
- **`calibrated_checkpoint_proportion_summary.csv`**,
  **`calibrated_checkpoint_parameters.csv`**,
  **`calibrated_checkpoint_incidence_data.csv`** — simulations run at the 100
  posterior draws. Read by `calibration_plot.R`.

### `script/`
- **`calibration.py`** — trains the SBI posterior, conditions on the target and
  writes 10,000 posterior draws. Requires Python with `torch`, `sbi`, `pandas`,
  `numpy`:

  ```sh
  cd 02_calibration/script
  python calibration.py
  ```

- **`calibration_plot.R`** — the paper figure. Left: posterior pairs plot
  (marginal densities on the diagonal, 2D densities below). Right: LHS-prior and
  calibrated HIV prevalence trajectories with the observed value, and a rotated
  histogram of final-year prevalence. Requires `data.table`, `dplyr`,
  `ggplot2`, `patchwork`, `GGally`, `MASS`, `scico`, `png`, `rlang`:

  ```sh
  cd 02_calibration/script
  Rscript calibration_plot.R
  ```

- **`common_theme.R`** — `theme_winter()`, `save_winter()` and the figure
  palette, sourced by `calibration_plot.R`.

### `output/`

| File | Description |
|------|-------------|
| `posterior_samples_mean_10000.csv` | 10,000 posterior draws from the seeded re-run (`calibration.py`) |
| `calibrated_full_panel_hiv_wsc.png` | posterior pairs plot + prior/calibrated trajectories + final-year histogram (`calibration_plot.R`) |
