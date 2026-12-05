"""
Model calibration via Simulation-Based Inference (SBI).

Uses a neural posterior estimator (SNPE) to calibrate five HIV-model parameters
to an observed HIV prevalence target. The training set is a Latin-hypercube
design of simulations; the estimator learns the mapping from (normalized)
parameters to (standardized) prevalence, and the posterior is then conditioned
on the observed target to recover plausible parameter values.

Inputs (in ../data/):
  proportion_summary.csv - simulated summary outcomes, one row per
                           (instance, year-category). We use the final
                           year-category prevalence per instance.
  parameters.csv         - full parameter table, one row per simulation
                           instance (wide format); the calibration parameters
                           are a subset of its columns.

Outputs (written to ../output/):
  posterior_samples_mean_10000.csv - 10,000 posterior draws (native scale)

Note: the original (unseeded) run produced ../data/posterior_samples_10000.csv,
which is what the paper figure and the downstream simulations use. This script
re-runs the same procedure with a fixed seed; its draws will differ slightly.

Run with script/ as the working directory:
    cd 02_calibration/script && python calibration.py

Requires Python with torch, sbi, pandas, and numpy.
"""

import os

import numpy as np
import pandas as pd
import torch
from sbi import utils as utils_sbi
from sbi.inference import SNPE


# Seed for reproducibility (SNPE training and posterior sampling are stochastic).
SEED = 0
np.random.seed(SEED)
torch.manual_seed(SEED)

# ---- Paths ------------------------------------------------------------------
data_dir = "../data"
out_dir = "../output"
os.makedirs(out_dir, exist_ok=True)

# ---- Load data --------------------------------------------------------------
df_sim = pd.read_csv(os.path.join(data_dir, "proportion_summary.csv"))
params = pd.read_csv(os.path.join(data_dir, "parameters.csv"))

# Parameters being calibrated (a subset of the columns in parameters.csv).
calib_params = [
    "transmission.probability.insertive.infected",
    "prop.casual.sex.acts",
    "prop.steady.sex.acts",
    "prep.bl.use.prop.0",  # == prep.bl.use.prop.1 in the data
    "transmission.probability.receptive.infected",
]
n_params = len(calib_params)

# ---- Build the training set (X, y) ------------------------------------------
# Summary statistic per instance: HIV prevalence in the final year-category.
prevalence_last = (
    df_sim.sort_values(["instance", "ycat"])
    .groupby("instance")
    .tail(1)
    .set_index("instance")
)
y_series = prevalence_last["mean_hiv_prevalence"]

# Align the parameter rows to the same instance order as the outcomes.
instances = y_series.index
X = params.set_index("instance").loc[instances, calib_params].values
y = y_series.values

# Normalize parameters to [0, 1] (per column).
X_min, X_max = X.min(axis=0), X.max(axis=0)
X_norm = (X - X_min) / (X_max - X_min)

# Standardize the observation.
y_mean, y_std = y.mean(), y.std()
y_norm = (y - y_mean) / y_std

# ---- Train the neural posterior estimator -----------------------------------
# Prior is uniform on the normalized [0, 1] hypercube.
prior = utils_sbi.BoxUniform(low=torch.zeros(n_params), high=torch.ones(n_params))

inference = SNPE(prior=prior)
inference.append_simulations(
    torch.tensor(X_norm, dtype=torch.float32),
    torch.tensor(y_norm.reshape(-1, 1), dtype=torch.float32),
)
inference.train()
posterior = inference.build_posterior()

# ---- Condition on the observed target ---------------------------------------
# Observed HIV prevalence (%) to calibrate to.
target = 29.490043
target_norm = (target - y_mean) / y_std

samples = posterior.sample((10000,), x=torch.tensor([[target_norm]]))
samples_norm = samples.numpy()  # posterior on the normalized [0, 1] scale

# Transform posterior samples back to the native parameter scale.
samples_native = samples_norm * (X_max - X_min) + X_min
samples_native_df = pd.DataFrame(samples_native, columns=calib_params)
samples_native_df.to_csv(
    os.path.join(out_dir, "posterior_samples_mean_10000.csv"), index=False
)

print(f"Posterior mean: {samples_native.mean(axis=0)}")
print(f"Posterior std: {samples_native.std(axis=0)}")
