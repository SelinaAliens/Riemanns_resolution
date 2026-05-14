#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Paper 39 — S(T) midpoint comparison figure."""
import os
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

OUT = ("C:/Users/selin/OneDrive/Desktop/The merkabit workspace/"
       "Science papers/Paper 39")

data = np.load(os.path.join(OUT, "paper39_S_T_v2_midpoint_data.npz"))
T_mid = data['T_mid']
S_emp = data['S_emp_centered']
S_arch = data['S_arch_mid']

with open(os.path.join(OUT, "paper39_S_T_v2_midpoint_results.json")) as f:
    rep = json.load(f)

fig, axes = plt.subplots(1, 3, figsize=(17, 5.5))

# ---- Panel 1: scatter ----
ax = axes[0]
ax.scatter(S_arch, S_emp, s=4, alpha=0.45, color='#2c5aa0',
           label=f'{len(S_arch)} midpoints')
lim = max(abs(S_emp).max(), abs(S_arch).max()) + 0.05
ax.plot([-lim, lim], [-lim, lim], 'r--', lw=1.5,
        label='y = x (perfect prediction)')
fit_slope, fit_intercept = np.polyfit(S_arch, S_emp, 1)
xx = np.linspace(-lim, lim, 100)
ax.plot(xx, fit_slope * xx + fit_intercept, 'g-', lw=1.0, alpha=0.7,
        label=f'least-sq fit: y = {fit_slope:.3f}x + {fit_intercept:+.3f}')
ax.set_xlabel('S_arch(T) = −(1/π) Σ_p (1/√p) sin(T log p)')
ax.set_ylabel('S_emp(T) = N_emp(T) − N_smooth(T) − 1/8')
ax.set_title(f"S_emp vs S_arch (midpoint eval)\n"
             f"Pearson r = {rep['correlation_overall']:.4f},  "
             f"variance explained = {rep['variance_explained_overall']:.4f}")
ax.legend(fontsize=8, loc='upper left')
ax.grid(alpha=0.3)
ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim)
ax.set_aspect('equal')

# ---- Panel 2: time series in a window ----
ax = axes[1]
# Show a window around T ∈ [1000, 1200] for visual demonstration
mask = (T_mid > 1000) & (T_mid < 1200)
ax.plot(T_mid[mask], S_emp[mask], 'o-', markersize=3, lw=0.7,
        color='#2c5aa0', label='S_emp(T_n)')
ax.plot(T_mid[mask], S_arch[mask], 's-', markersize=3, lw=0.7,
        color='#d35400', label='S_arch(T_n)', alpha=0.85)
ax.set_xlabel('T (zero midpoint)')
ax.set_ylabel('S(T)')
ax.set_title('S_emp and S_arch tracking, T ∈ [1000, 1200]\n'
             '(architectural prediction follows oscillation pointwise)')
ax.legend(fontsize=9)
ax.grid(alpha=0.3)

# ---- Panel 3: per-band correlation ----
ax = axes[2]
bands = rep['band_results']
T_centers = [(b['T_lo'] + b['T_hi']) / 2 for b in bands]
corrs = [b['correlation'] for b in bands]
var_expl = [b['variance_explained'] for b in bands]
n_per = [b['n_midpoints'] for b in bands]

ax.bar(range(len(bands)), corrs, color='#4a90d9', edgecolor='black',
       alpha=0.8, label='Pearson correlation')
for i, b in enumerate(bands):
    ax.text(i, corrs[i] + 0.02, f"{corrs[i]:.3f}",
            ha='center', va='bottom', fontsize=8)
    ax.text(i, -0.05, f"n={n_per[i]}", ha='center', va='top',
            fontsize=7, color='gray')

ax.axhline(0.9, color='red', linestyle='--', linewidth=1.3,
           label='r = 0.9 (strong prediction)')
ax.axhline(0.97, color='green', linestyle='--', linewidth=1.0,
           label=f"overall r = {rep['correlation_overall']:.3f}")

ax.set_xticks(range(len(bands)))
ax.set_xticklabels([f"[{b['T_lo']:.0f},{b['T_hi']:.0f}]" for b in bands],
                   rotation=40, ha='right', fontsize=8)
ax.set_ylabel('Pearson correlation r')
ax.set_title('Per-band correlation\n(high T saturates at r ≈ 0.98)')
ax.legend(fontsize=8, loc='lower right')
ax.grid(alpha=0.3, axis='y')
ax.set_ylim(-0.1, 1.05)

fig.suptitle(f'Paper 39 §next-precision — Architecture predicts oscillating S(T) of Riemann zero count\n'
             f"S_arch(T) = −(1/π) Σ_p (1/√p) sin(T log p) — the Hilbert-transform partner of the log-prime drive D(t)\n"
             f"Overall: r = {rep['correlation_overall']:.4f}, "
             f"variance explained = {rep['variance_explained_overall']*100:.1f}%, "
             f"{rep['n_midpoints']} midpoints, T ∈ [{rep['T_range'][0]:.1f}, {rep['T_range'][1]:.1f}]",
             fontsize=11)
plt.tight_layout()

out_path = os.path.join(OUT, "paper39_S_T_fig.png")
plt.savefig(out_path, dpi=150, bbox_inches='tight')
print(f"✓ wrote {out_path}")
plt.close()
