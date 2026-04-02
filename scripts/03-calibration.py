## ===========================================
## DDUADS Workflow - Calibration with SBI
## ===========================================

import torch
import numpy as np
import pandas as pd
from sbi import utils as utils_sbi
from sbi.inference import SNPE
import sbi.analysis


import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import gaussian_kde

## =============================
## Load simulation data and parameters
## =============================

df_sim = pd.read_csv('experiments/251117_lhs_5d/analysis_files/proportion_summary.csv')
params = pd.read_csv('experiments/251117_lhs_5d/analysis_files/parameters.csv')

calib_params = [
    "transmission.probability.insertive.infected",
    "prop.casual.sex.acts",
    "prop.steady.sex.acts",
    "prep.bl.use.prop.0",
    "transmission.probability.receptive.infected"
]

# Compute mean prevalence per instance (last year)
prevalence_last = df_sim.sort_values(['instance', 'ycat']).groupby('instance').tail(1)
y = prevalence_last.groupby('instance')['mean_hiv_prevalence'].mean().values

# Get parameters for each instance
X = params.set_index('instance').loc[prevalence_last['instance'].unique(), calib_params].values

# Normalize to [0, 1]
X_min, X_max = X.min(axis=0), X.max(axis=0)
X_norm = (X - X_min) / (X_max - X_min)

# Standardize observations
y_mean, y_std = y.mean(), y.std()
y_norm = (y - y_mean) / y_std


## =============================
## SBI Inference
## =============================

# Define prior (uniform on [0, 1])
prior = utils_sbi.BoxUniform(low=torch.zeros(5), high=torch.ones(5))

# Train SBI
inference = SNPE(prior=prior)
inference.append_simulations(
    torch.tensor(X_norm, dtype=torch.float32),
    torch.tensor(y_norm.reshape(-1, 1), dtype=torch.float32)
)
posterior = inference.train()

# Infer: condition on target prevalence of 29%
target = 29.490043

target_norm = (target - y_mean) / y_std
posterior = inference.build_posterior()
samples = posterior.sample((10000,), x=torch.tensor([[target_norm]]))

# Transform back to original scale
samples_native = samples.numpy() * (X_max - X_min) + X_min
samples_native_df = pd.DataFrame(samples_native)
samples_native_df.to_csv('data/251117_lhs_5d/posterior_samples_10000.csv', index=False)

print(f"Posterior mean: {samples_native.mean(axis=0)}")
print(f"Posterior std: {samples_native.std(axis=0)}")

## =============================
## Visualization
## =============================

fig, axes = plt.subplots(2, 3, figsize=(15, 10))
axes = axes.flatten()

for i, param in enumerate(calib_params):
    ax = axes[i]
    ax.hist(samples_native[:, i], bins=50, alpha=0.7, edgecolor='black')
    ax.axvline(samples_native[:, i].mean(), color='red', linestyle='--', linewidth=2, label='Mean')
    ax.set_xlabel(param)
    ax.set_ylabel('Frequency')
    ax.legend()

plt.tight_layout()
plt.savefig('analysis/251117_lhs_5d/plots/posterior_marginals.png', dpi=300)
plt.show()

# Pairplot of posterior samples
df_samples = pd.DataFrame(samples_native, columns=calib_params)
g = sns.pairplot(df_samples, diag_kind='hist', plot_kws={'alpha': 0.5})
g.figure.suptitle('Posterior Samples - Pairplot', y=1.001)
plt.show()

# Prior vs Posterior comparison
fig, axes = plt.subplots(1, 5, figsize=(18, 4))
for i, param in enumerate(calib_params):
    ax = axes[i]
    ax.hist(X_norm[:, i], bins=30, alpha=0.5, label='Prior (training sims)', edgecolor='black')
    ax.hist(samples_native[:, i] / (X_max[i] - X_min[i]) - X_min[i] / (X_max[i] - X_min[i]), 
            bins=30, alpha=0.5, label='Posterior', edgecolor='black')
    ax.set_xlabel(param)
    ax.set_ylabel('Frequency')
    ax.legend()

plt.tight_layout()
plt.show()


n_params = len(calib_params)
fig, axes = plt.subplots(n_params, n_params, figsize=(16, 16))

for i in range(n_params):
    for j in range(n_params):
        ax = axes[i, j]
        
        if i == j:
            # Diagonal: 1D density
            kde = gaussian_kde(samples_native[:, i])
            x_range = np.linspace(samples_native[:, i].min(), samples_native[:, i].max(), 200)
            density = kde(x_range)
            
            ax.fill_between(x_range, density, alpha=0.7, color='steelblue')
            ax.plot(x_range, density, 'k-', linewidth=1.5)
            ax.set_ylabel('Density')
            
        else:
            # Off-diagonal: 2D contour
            xy = np.vstack([samples_native[:, j], samples_native[:, i]])
            kde = gaussian_kde(xy)
            
            x = np.linspace(samples_native[:, j].min(), samples_native[:, j].max(), 100)
            y = np.linspace(samples_native[:, i].min(), samples_native[:, i].max(), 100)
            X, Y = np.meshgrid(x, y)
            positions = np.vstack([X.ravel(), Y.ravel()])
            Z = kde(positions).reshape(X.shape)
            
            contour = ax.contourf(X, Y, Z, levels=12, cmap='viridis', alpha=0.8)
            ax.contour(X, Y, Z, levels=6, colors='black', alpha=0.3, linewidths=0.5)
        
        # Labels
        if i == n_params - 1:
            ax.set_xlabel(calib_params[j], fontsize=9)
        else:
            ax.set_xlabel('')
        
        if j == 0:
            ax.set_ylabel(calib_params[i], fontsize=9)
        else:
            ax.set_ylabel('')
        
        ax.tick_params(labelsize=8)

plt.tight_layout()
plt.show()

## =============================
## Exporting Posterior Samples
## =============================

samples_100 = posterior.sample((100,), x=torch.tensor([[target_norm]]))

## transform parameters to their native scale
samples_100_native = samples_100.numpy() * (X_max - X_min) + X_min

samples_100_native_df = pd.DataFrame(samples_100_native)
samples_100_native_df.columns = calib_params

samples_100_native_df.to_csv('data/251117_lhs_5d/posterior_samples_100.csv', index=False)

print(f"Posterior mean: {samples_100_native.mean(axis=0)}")
print(f"Posterior std: {samples_100_native.std(axis=0)}")
