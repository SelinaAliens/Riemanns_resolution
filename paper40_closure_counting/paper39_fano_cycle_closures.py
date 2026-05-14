#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Paper 39 — Fano-cycle closure simulation: the right framing.

The architecture is a VESSEL containing matter loops cycling through the
Fano plane. Each closure event = one matter quantum emerged from the
antimatter confined sector = one Riemann zero.

The cycle-counting function:
  N_arch(T) = N_smooth(T) + S_arch(T)
  N_smooth(T) = (T/2π) log(T/2π e) + 7/8        (smooth attempt density)
  S_arch(T)  = -(1/π) Σ_p (1/√p) sin(T log p)   (sub-leading oscillation,
                                                  Paper 39 §4.5, r=0.974)

A Fano-cycle CLOSURE occurs at heights T_n where the architecture's
cycle counter passes through half-integer values:
  N_arch(T_n) = n - 1/2

This is the architectural analog of Backlund's classical formula
N(T) = θ(T)/π + 1 + S(T) with the substitution S → S_arch.

The test: compute N_arch(T), find its half-integer crossings T_n = γ_n^arch,
compare to cached γ_n. If γ_n^arch ≈ γ_n^emp, the Fano-cycle vessel
prediction is empirically confirmed AT POINTWISE PRECISION OF SPECIFIC
ZERO TIMESTAMPS, not just smooth density agreement.

This closes the chain of Paper 39 v1 (smooth density), Paper 39 §4.5
(sub-leading oscillation, 94% var), and now §4.6 (specific γ_n times
from architecture-only computation).
"""
import os
import json
import numpy as np
from sympy import primerange
from scipy.optimize import brentq

OUT = ("C:/Users/selin/OneDrive/Desktop/The merkabit workspace/"
       "Science papers/Paper 39")

# ----------------------------------------------------------------------
# Setup
# ----------------------------------------------------------------------
print("=" * 72)
print("Paper 39 — Fano-cycle closure simulation")
print("=" * 72)
print()

# Cached zeros (empirical)
gammas_emp = np.load(os.path.join(OUT, "first_2000_zeros.npz"))['gamma']
print(f"Loaded {len(gammas_emp)} empirical γ_n.")

# Primes
PRIMES = np.array(list(primerange(2, 100001)), dtype=float)
log_p = np.log(PRIMES)
inv_sqrt_p = 1.0 / np.sqrt(PRIMES)
inv_p = 1.0 / PRIMES
print(f"Primes loaded: {len(PRIMES)} primes up to {PRIMES[-1]:.0f}")
print()


def N_smooth(T):
    """RvM smooth count term."""
    return (T / (2 * np.pi)) * np.log(T / (2 * np.pi * np.e)) + 7 / 8


def S_arch(T, cutoff=None, with_k2=True):
    """Architectural prediction for the oscillating S(T) correction:
       leading + k=2 Euler-product term."""
    if cutoff is None:
        cutoff = len(PRIMES)
    lp = log_p[:cutoff]
    isp = inv_sqrt_p[:cutoff]
    ip = inv_p[:cutoff]
    # T can be scalar or array
    T = np.atleast_1d(T).astype(float)
    phase = T[:, None] * lp[None, :]
    leading = np.sum(isp[None, :] * np.sin(phase), axis=1)
    if with_k2:
        k2 = 0.5 * np.sum(ip[None, :] * np.sin(2 * phase), axis=1)
    else:
        k2 = 0
    out = -(1.0 / np.pi) * (leading + k2)
    return out.item() if out.size == 1 else out


def N_arch(T, cutoff=None):
    """Architecture's cumulative cycle-attempt count."""
    return N_smooth(T) + S_arch(T, cutoff=cutoff)


# ----------------------------------------------------------------------
# Find half-integer crossings: γ_n^arch
# ----------------------------------------------------------------------

print("Computing γ_n^arch = roots of N_arch(T) − (n − 0.5) = 0...")
print()

def find_crossings(n_max=2000, T_max=2520):
    """For n = 1..n_max, find T_n such that N_arch(T_n) = n - 0.5."""
    gammas_arch = np.zeros(n_max)
    failures = []

    # Pre-compute N_arch on dense grid for initial bracket guesses
    T_grid = np.linspace(10, T_max, 10000)
    N_grid = N_arch(T_grid)

    for n in range(1, n_max + 1):
        target = n - 0.5
        # Find brackets where N_grid crosses target
        diffs = N_grid - target
        sign_changes = np.where(np.diff(np.sign(diffs)) != 0)[0]
        if len(sign_changes) == 0:
            failures.append(n)
            continue
        # Use first crossing
        i = sign_changes[0]
        T_lo, T_hi = T_grid[i], T_grid[i + 1]
        try:
            T_root = brentq(lambda T: N_arch(T) - target, T_lo, T_hi,
                            xtol=1e-8)
            gammas_arch[n - 1] = T_root
        except Exception as e:
            failures.append(n)
            gammas_arch[n - 1] = np.nan

        if n % 200 == 0:
            print(f"  n={n}, γ^arch = {gammas_arch[n-1]:.6f}, "
                  f"γ^emp = {gammas_emp[n-1]:.6f}, "
                  f"diff = {gammas_arch[n-1] - gammas_emp[n-1]:+.6f}")
    return gammas_arch, failures


gammas_arch, failures = find_crossings(n_max=2000, T_max=2520)

if failures:
    print(f"  ✗ {len(failures)} failures: n = {failures[:10]}")
print()

# ----------------------------------------------------------------------
# Compare γ_n^arch to γ_n^emp
# ----------------------------------------------------------------------

mask = ~np.isnan(gammas_arch)
g_arch = gammas_arch[mask]
g_emp = gammas_emp[mask]

diff = g_arch - g_emp

print("=" * 72)
print("COMPARISON: γ_n^arch vs γ_n^emp (cached)")
print("=" * 72)
print()
print(f"  N successful predictions: {len(g_arch)} / {len(gammas_arch)}")
print()
print(f"  Difference γ^arch − γ^emp:")
print(f"    mean:        {np.mean(diff):+.6f}")
print(f"    median:      {np.median(diff):+.6f}")
print(f"    std:         {np.std(diff):.6f}")
print(f"    max |diff|:  {np.max(np.abs(diff)):.6f}")
print(f"    median |diff|: {np.median(np.abs(diff)):.6f}")
print()

# Per-band stats
print("Per-band:")
print(f"  {'n_lo':>5s}-{'n_hi':>5s}  {'<γ>':>10s}  {'<|Δγ|>':>9s}  {'std Δ':>8s}  {'max |Δ|':>9s}")
band_edges_n = [1, 100, 250, 500, 1000, 1500, 2000]
band_results = []
for i in range(len(band_edges_n) - 1):
    lo, hi = band_edges_n[i], band_edges_n[i + 1]
    sub_mask = (np.arange(len(diff)) >= lo - 1) & (np.arange(len(diff)) < hi)
    sub_diff = diff[sub_mask]
    sub_emp = g_emp[sub_mask]
    if len(sub_diff) < 5:
        continue
    print(f"  {lo:>5d}-{hi:>5d}  {np.mean(sub_emp):>10.2f}  "
          f"{np.mean(np.abs(sub_diff)):>9.5f}  {np.std(sub_diff):>8.5f}  "
          f"{np.max(np.abs(sub_diff)):>9.5f}")
    band_results.append({
        'n_lo': lo, 'n_hi': hi,
        'mean_gamma_in_band': float(np.mean(sub_emp)),
        'mean_abs_diff': float(np.mean(np.abs(sub_diff))),
        'std_diff': float(np.std(sub_diff)),
        'max_abs_diff': float(np.max(np.abs(sub_diff))),
    })
print()

# Compare to local mean spacing scale
print("Context: typical Riemann zero spacing at height T is 2π/log(T/2π).")
print(f"  At T = {g_emp[0]:.1f}: spacing = {2*np.pi/np.log(g_emp[0]/(2*np.pi)):.4f}")
print(f"  At T = {g_emp[-1]:.1f}: spacing = {2*np.pi/np.log(g_emp[-1]/(2*np.pi)):.4f}")
print(f"  Architectural prediction error: median |Δγ| = "
      f"{np.median(np.abs(diff)):.5f}")
print(f"  Ratio prediction-error / typical-spacing at high T: "
      f"{np.median(np.abs(diff)) / (2*np.pi/np.log(g_emp[-1]/(2*np.pi))):.4f}")
print()

# Save
np.savez(os.path.join(OUT, "paper39_fano_cycle_data.npz"),
         gammas_arch=gammas_arch, gammas_emp=gammas_emp, diff=diff)

report = {
    'description': 'Paper 39 Fano-cycle closure simulation',
    'method': ('Architecture cycles through Fano plane; each cycle closure '
               'is one γ_n event. The cycle-counter function is '
               'N_arch(T) = N_smooth(T) + S_arch(T) with S_arch built from '
               'log-prime modes. γ_n^arch = solutions of '
               'N_arch(T_n) = n − 0.5.'),
    'n_predictions': int(len(g_arch)),
    'n_failures': int(len(failures)),
    'overall': {
        'mean_diff': float(np.mean(diff)),
        'median_diff': float(np.median(diff)),
        'std_diff': float(np.std(diff)),
        'max_abs_diff': float(np.max(np.abs(diff))),
        'median_abs_diff': float(np.median(np.abs(diff))),
    },
    'band_results': band_results,
    'first_30_predictions': [
        {'n': int(i+1),
         'gamma_arch': float(gammas_arch[i]),
         'gamma_emp':  float(gammas_emp[i]),
         'diff':       float(gammas_arch[i] - gammas_emp[i])}
        for i in range(min(30, len(gammas_arch))) if not np.isnan(gammas_arch[i])
    ],
}
with open(os.path.join(OUT, "paper39_fano_cycle_results.json"), 'w') as f:
    json.dump(report, f, indent=2)
print(f"✓ wrote paper39_fano_cycle_data.npz + paper39_fano_cycle_results.json")
print()

# First 30 predictions table
print("First 30 predictions (γ^arch vs γ^emp):")
print(f"  {'n':>3s}  {'γ^arch':>11s}  {'γ^emp':>11s}  {'Δγ':>10s}")
for i in range(min(30, len(gammas_arch))):
    if np.isnan(gammas_arch[i]):
        continue
    d = gammas_arch[i] - gammas_emp[i]
    print(f"  {i+1:>3d}  {gammas_arch[i]:>11.6f}  {gammas_emp[i]:>11.6f}  {d:>+10.6f}")

print()
print("=" * 72)
print("INTERPRETATION")
print("=" * 72)
print(f"""
The architecture's cycle-counter N_arch(T) = N_smooth(T) + S_arch(T),
inverted to find half-integer crossings T_n, gives γ_n^arch.

Empirical comparison:
  median |γ^arch − γ^emp|: {np.median(np.abs(diff)):.5f}
  std(γ^arch − γ^emp):     {np.std(diff):.5f}
  max |γ^arch − γ^emp|:    {np.max(np.abs(diff)):.5f}
  typical spacing at high T: ≈1.0

If median |Δγ| ≪ typical spacing: the architecture predicts SPECIFIC
zero timestamps, not just statistical agreement. Each γ_n is the time
of one Fano-cycle closure in the vessel.

If median |Δγ| ≳ spacing: prediction is at distribution level only;
specific timestamps depend on higher-order corrections not in S_arch.

The empirical median |Δγ| of {np.median(np.abs(diff)):.5f} compared to
typical spacing ~1.0 at high T tells us where the architecture stands
relative to specific-timestamp prediction.
""")
