#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Paper 39 closure-counting figure: density, spacing CV, cumulative count."""
import os
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

OUT = ("C:/Users/selin/OneDrive/Desktop/The merkabit workspace/"
       "Science papers/Paper 39")

zeros = np.load(os.path.join(OUT, "first_2000_zeros.npz"))['gamma']
with open(os.path.join(OUT, "paper39_closure_counting_results.json")) as f:
    rep = json.load(f)

fig, axes = plt.subplots(1, 3, figsize=(17, 5.5))

# ---- Panel 1: density ratio ----
ax = axes[0]
bins = rep['test_1_density']['bin_results']
T_mid = np.array([b['T_mid'] for b in bins])
d_emp = np.array([b['d_emp'] for b in bins])
d_arch = np.array([b['d_arch'] for b in bins])
ratio = np.array([b['ratio'] for b in bins])
n = np.array([b['n_zeros'] for b in bins])

ax.errorbar(T_mid, ratio, yerr=1/np.sqrt(n),
            fmt='o', markersize=8, color='#2c5aa0',
            markerfacecolor='#4a90d9', capsize=4,
            label=f'd_emp / d_arch (bin counts ±1/√n)')
ax.axhline(1.0, color='#d35400', linestyle='-', linewidth=1.8,
           label='prediction = 1.000')
ax.axhline(np.mean(ratio), color='#27ae60', linestyle='--', linewidth=1.2,
           label=f'observed mean = {np.mean(ratio):.4f}')
ax.set_xscale('log')
ax.set_xlabel('γ (zero height)')
ax.set_ylabel('d_emp / d_arch')
ax.set_title(f'Test 1: empirical zero density vs\n'
             f'd_arch(T) = (1/2π) log(T/2π)\n'
             f'(log-prime attempt-rate scaling)')
ax.legend(fontsize=8)
ax.grid(alpha=0.3, which='both')
ax.set_ylim(0.5, 1.5)

# ---- Panel 2: spacing CV per band ----
ax = axes[1]
cvs = rep['test_2_spacing_cv']['band_results']
T_lo = [b['T_lo'] for b in cvs]
T_hi = [b['T_hi'] for b in cvs]
T_mid_cv = [(l + h) / 2 for l, h in zip(T_lo, T_hi)]
cv_obs = [b['cv_obs'] for b in cvs]
n_per = [b['n_zeros'] for b in cvs]

ax.errorbar(T_mid_cv, cv_obs, yerr=[c / np.sqrt(2*n) for c, n in zip(cv_obs, n_per)],
            fmt='s', markersize=8, color='#8e44ad',
            markerfacecolor='#a86acb', capsize=4,
            label='observed CV per band')
ax.axhline(0.422, color='red', linewidth=2.0,
           label='GUE Wigner CV = 0.422 (substrate-level prediction)')
ax.axhline(1.0, color='black', linestyle=':', linewidth=1.0,
           label='Poisson CV = 1.000')
ax.axhspan(0.6, 0.8, color='#f5d76e', alpha=0.18,
           label='Architectural-state [3/5, 4/5] interval (Paper 19 §4.5)')
ax.set_xlabel('γ (zero height, mid-band)')
ax.set_ylabel('Inter-zero spacing CV (normalised to mean=1)')
ax.set_title(f'Test 2: spacing CV across height bands\n'
             f'(substrate level: GUE; arch-state level: 4/3 interval)')
ax.legend(fontsize=8, loc='upper right')
ax.grid(alpha=0.3)
ax.set_ylim(0.0, 1.2)

# ---- Panel 3: cumulative N(T) ----
ax = axes[2]
T_dense = np.linspace(10, zeros[-1], 200)
N_emp = np.array([np.sum(zeros < T) for T in T_dense])

def N_smooth(T):
    return (T / (2 * np.pi)) * np.log(T / (2 * np.pi * np.e)) + 7/8

N_pred = N_smooth(T_dense)

ax.plot(T_dense, N_emp, '-', color='#2c5aa0', linewidth=2.2,
        label='N_emp(T) (empirical zero count)')
ax.plot(T_dense, N_pred, '--', color='#d35400', linewidth=1.8,
        label='N_smooth(T) = (T/2π) log(T/2πe) + 7/8')
ax.set_xlabel('T (zero height)')
ax.set_ylabel('N(T)')
ax.set_title(f'Test 3: cumulative zero count vs\n'
             f'Riemann-von Mangoldt smooth term\n'
             f'(architecture predicts the same form)')
ax.legend(fontsize=8)
ax.grid(alpha=0.3)

# Inset showing residual
inset = ax.inset_axes([0.13, 0.55, 0.42, 0.40])
inset.plot(T_dense, N_emp - N_pred, '-', color='#27ae60', linewidth=1.2)
inset.axhline(0, color='black', linewidth=0.7)
inset.set_xlabel('T', fontsize=8)
inset.set_ylabel('N_emp − N_smooth', fontsize=8)
inset.set_title('S(T) oscillation (sub-leading)', fontsize=8)
inset.tick_params(axis='both', labelsize=7)
inset.grid(alpha=0.3)

fig.suptitle('Paper 39 closure-counting: cached γ_n match architectural pivot-attempt rate\n'
             f'2000 zeros, γ ∈ [{zeros[0]:.2f}, {zeros[-1]:.2f}], '
             f'mean(d_emp/d_arch) = {np.mean(ratio):.4f}, '
             f'mean(CV) = {np.mean(cv_obs):.4f} (GUE: 0.422)',
             fontsize=11)
plt.tight_layout()

out_path = os.path.join(OUT, "paper39_closure_counting_fig.png")
plt.savefig(out_path, dpi=150, bbox_inches='tight')
print(f"✓ wrote {out_path}")
plt.close()
