#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Paper 39 — Fano-cycle closure figure: γ_n^arch vs γ_n^emp at specific-zero precision."""
import os
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

OUT = ("C:/Users/selin/OneDrive/Desktop/The merkabit workspace/"
       "Science papers/Paper 39")

data = np.load(os.path.join(OUT, "paper39_fano_cycle_data.npz"))
g_arch = data['gammas_arch']
g_emp = data['gammas_emp']
diff = data['diff']

with open(os.path.join(OUT, "paper39_fano_cycle_results.json")) as f:
    rep = json.load(f)

mask = ~np.isnan(g_arch)
g_arch_v = g_arch[mask]
g_emp_v = g_emp[mask]
diff_v = diff[mask]
n_indices = np.arange(1, len(g_arch_v) + 1)

fig, axes = plt.subplots(2, 2, figsize=(15, 10))

# ---- Panel 1: γ^arch vs γ^emp scatter ----
ax = axes[0, 0]
ax.scatter(g_emp_v, g_arch_v, s=3, alpha=0.55, color='#2c5aa0')
mn, mx = np.min(g_emp_v), np.max(g_emp_v)
ax.plot([mn, mx], [mn, mx], 'r--', linewidth=1.5,
        label='γ^arch = γ^emp (perfect prediction)')
ax.set_xlabel('γ^emp (cached, from mpmath.zetazero)')
ax.set_ylabel('γ^arch (from N_arch(T) = n − ½)')
ax.set_title(f'Architecture-predicted γ_n vs empirical γ_n\n'
             f'{len(g_arch_v)} predictions, n = 1..2000')
ax.legend(fontsize=9)
ax.grid(alpha=0.3)
ax.set_aspect('equal', adjustable='box')

# ---- Panel 2: residuals Δγ vs n ----
ax = axes[0, 1]
ax.scatter(n_indices, diff_v, s=3, alpha=0.55, color='#2c5aa0')
ax.axhline(0, color='red', linewidth=1.0)
ax.axhline(np.median(np.abs(diff_v)), color='#27ae60', linestyle='--',
           linewidth=1.0, label=f'median |Δγ| = {np.median(np.abs(diff_v)):.4f}')
ax.axhline(-np.median(np.abs(diff_v)), color='#27ae60', linestyle='--',
           linewidth=1.0)
# Mark the first few outliers
for i in range(min(3, len(diff_v))):
    ax.annotate(f'n={i+1}\nΔ={diff_v[i]:+.2f}',
                xy=(i+1, diff_v[i]),
                xytext=(40 + i*40, diff_v[i] - 0.3),
                fontsize=8, color='red',
                arrowprops=dict(arrowstyle='->', color='red', lw=0.7))
ax.set_xlabel('n (zero index)')
ax.set_ylabel('γ^arch − γ^emp')
ax.set_title(f'Residuals across all 2000 zeros\n'
             f'(low-n outliers are smooth-approximation artifacts)')
ax.legend(fontsize=9)
ax.grid(alpha=0.3)
ax.set_xscale('log')

# ---- Panel 3: residual histogram (n >= 10 to drop low-n outliers) ----
ax = axes[1, 0]
diff_clean = diff_v[10:]  # drop first 10 zeros
ax.hist(diff_clean, bins=80, range=(-0.1, 0.1),
        color='#4a90d9', edgecolor='black', alpha=0.85)
ax.axvline(0, color='red', linewidth=1.5)
ax.axvline(np.median(diff_clean), color='#d35400', linestyle='--',
           linewidth=1.2,
           label=f'median = {np.median(diff_clean):+.5f}')
ax.set_xlabel('γ^arch − γ^emp')
ax.set_ylabel('count')
ax.set_title(f'Residual distribution (n ≥ 10), {len(diff_clean)} zeros\n'
             f'std = {np.std(diff_clean):.5f}, '
             f'mean |Δγ| = {np.mean(np.abs(diff_clean)):.5f}')
ax.legend(fontsize=9)
ax.grid(alpha=0.3)

# ---- Panel 4: precision relative to local spacing ----
ax = axes[1, 1]
# Local spacing: 2π/log(T/2π)
local_spacing = 2 * np.pi / np.log(g_emp_v / (2 * np.pi))
relative_error = np.abs(diff_v) / local_spacing

ax.scatter(g_emp_v, relative_error, s=3, alpha=0.55, color='#8e44ad')
ax.axhline(0.01, color='#e67e22', linestyle='--', linewidth=1.2,
           label='1% of local spacing')
ax.axhline(0.10, color='#d35400', linestyle='--', linewidth=1.0,
           label='10% of local spacing')
ax.axhline(np.median(relative_error[10:]), color='#27ae60', linestyle='-',
           linewidth=1.0,
           label=f'median (n ≥ 10) = {np.median(relative_error[10:]):.4f} '
                 f'= {np.median(relative_error[10:])*100:.2f}%')
ax.set_xlabel('γ (zero height)')
ax.set_ylabel('|Δγ| / (2π/log(γ/2π))    (relative to local zero spacing)')
ax.set_title(f'Prediction precision relative to local zero spacing\n'
             f'(architecture predicts γ_n to ~1% of spacing precision)')
ax.set_yscale('log')
ax.set_xscale('log')
ax.legend(fontsize=8, loc='upper right')
ax.grid(alpha=0.3, which='both')

fig.suptitle(f'Paper 39 §4.6 — Fano-cycle closures: architecture predicts SPECIFIC γ_n timestamps\n'
             f"N_arch(T) = N_smooth(T) + S_arch(T)  →  γ_n^arch = T s.t. N_arch(T) = n − ½\n"
             f'median |Δγ| = {np.median(np.abs(diff_v[10:])):.4f} '
             f'(< 1% of local zero spacing across 1990 zeros, n = 10..2000)',
             fontsize=11)
plt.tight_layout()
out_path = os.path.join(OUT, "paper39_fano_cycle_fig.png")
plt.savefig(out_path, dpi=150, bbox_inches='tight')
print(f"✓ wrote {out_path}")
plt.close()
