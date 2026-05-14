#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Paper 39 follow-up — S(T) sub-leading oscillation test.

The architecture predicts:
  S_arch(T) = -(1/π) Σ_p (1/√p) sin(T log p)

derived from the Euler product log ζ(1/2 + iT) ≈ Σ_p (1/√p) e^{-iT log p},
giving arg ζ(1/2 + iT) ≈ -Σ_p (1/√p) sin(T log p), so
S(T) = (1/π) arg ζ(1/2 + iT) ≈ -(1/π) Σ_p (1/√p) sin(T log p).

Note: this is the architectural prediction *if* the closure-counting framing
is correct. The log-prime drive D(t) = Σ_p (1/√p) cos(t log p) of the
substrate is the *cosine* partner; S_arch(T) is the *sine* partner. They
are Hilbert-transform pairs and constitute the architecture's prediction
for both the driving function (Re log ζ on the critical line) and the
oscillating-zero-count correction (Im log ζ).

Empirical:
  S_emp(T) = N_emp(T) - N_smooth(T)
           = (number of γ_n < T) - [(T/2π) log(T/2π e) + 7/8]

Test:
  1. Compute S_emp(T) on a dense grid in T using cached zeros.
  2. Compute S_arch(T) on the same grid using primes up to cutoff.
  3. Correlate, plot, residuals.

If S_arch and S_emp agree (high correlation, small residuals), the
architectural framework predicts not just the smooth term but the
oscillating correction — a much sharper test than just the density.
"""
import os
import json
import numpy as np
from sympy import primerange

OUT = ("C:/Users/selin/OneDrive/Desktop/The merkabit workspace/"
       "Science papers/Paper 39")

# ----------------------------------------------------------------------
# Load cached zeros
# ----------------------------------------------------------------------

zeros = np.load(os.path.join(OUT, "first_2000_zeros.npz"))['gamma']
print(f"Loaded {len(zeros)} cached γ from first_2000_zeros.npz")
print(f"  γ range: {zeros[0]:.4f} ... {zeros[-1]:.4f}")
print()


# ----------------------------------------------------------------------
# N_smooth and S_emp
# ----------------------------------------------------------------------

def N_smooth(T):
    """Riemann-von Mangoldt smooth term."""
    T = np.atleast_1d(T)
    return (T / (2 * np.pi)) * np.log(T / (2 * np.pi * np.e)) + 7 / 8


def S_emp(T_arr, zeros):
    """S_emp(T) = N_emp(T) - N_smooth(T).
    N_emp(T) = number of zeros strictly less than T (integer-valued, jumps at γ_n).
    """
    T_arr = np.atleast_1d(T_arr)
    N_emp = np.searchsorted(zeros, T_arr, side='right')
    return N_emp - N_smooth(T_arr)


# ----------------------------------------------------------------------
# S_arch from log-prime sine sum
# ----------------------------------------------------------------------

print("Generating primes up to 10^5...")
primes = np.array(list(primerange(2, 100001)), dtype=float)
log_primes = np.log(primes)
inv_sqrt_primes = 1.0 / np.sqrt(primes)
print(f"  {len(primes)} primes loaded")
print()


def S_arch(T_arr, prime_cutoff=None):
    """S_arch(T) = -(1/π) Σ_{p ≤ cutoff} (1/√p) sin(T log p).

    With higher-order correction from k=2 term of Euler-product log expansion:
      log ζ(s) = Σ_p Σ_k p^(-ks)/k
    leading + next-leading:
      arg ζ(1/2+iT) ≈ -Σ_p (1/√p) sin(T log p)
                     -(1/2) Σ_p (1/p) sin(2T log p)
    """
    T_arr = np.atleast_1d(T_arr).astype(float)
    if prime_cutoff is None:
        prime_cutoff = len(primes)
    p_active = primes[:prime_cutoff]
    log_p = log_primes[:prime_cutoff]
    inv_sqrt = inv_sqrt_primes[:prime_cutoff]
    inv_p = 1.0 / p_active

    # Leading: Σ (1/√p) sin(T log p)
    # T_arr: (N,), log_p: (M,) → (N, M)
    phase = T_arr[:, None] * log_p[None, :]
    leading = np.sum(inv_sqrt[None, :] * np.sin(phase), axis=1)

    # k=2 correction: (1/2) Σ (1/p) sin(2T log p)
    phase2 = 2 * phase
    correction_k2 = 0.5 * np.sum(inv_p[None, :] * np.sin(phase2), axis=1)

    return -(1.0 / np.pi) * (leading + correction_k2)


# ----------------------------------------------------------------------
# Compute on dense T grid
# ----------------------------------------------------------------------

print("Computing S_emp(T) and S_arch(T) on dense grid...")
T_grid = np.linspace(15, 2500, 5000)

S_emp_vals = S_emp(T_grid, zeros)
S_arch_vals = S_arch(T_grid, prime_cutoff=len(primes))

# ----------------------------------------------------------------------
# Comparison statistics
# ----------------------------------------------------------------------

print()
print("=" * 72)
print("S(T) comparison statistics")
print("=" * 72)
print()

correlation = np.corrcoef(S_emp_vals, S_arch_vals)[0, 1]
print(f"Pearson correlation S_emp vs S_arch: {correlation:.4f}")

# Note: S_emp has integer jumps, so it differs from a smooth S by a sawtooth
# of amplitude ~1/2. The proper comparison is the smooth (locally averaged)
# part of S_emp vs S_arch.

# Compute moving average of S_emp to smooth out the jumps
def moving_average(x, window):
    return np.convolve(x, np.ones(window) / window, mode='same')

S_emp_smooth = moving_average(S_emp_vals, window=50)

corr_smoothed = np.corrcoef(S_emp_smooth, S_arch_vals)[0, 1]
print(f"Pearson corr S_emp_smoothed (window=50) vs S_arch: {corr_smoothed:.4f}")
print()

# Residual
residual = S_emp_smooth - S_arch_vals
print(f"Residual S_emp_smoothed − S_arch:")
print(f"  mean:   {np.mean(residual):.4f}")
print(f"  std:    {np.std(residual):.4f}")
print(f"  max|·|: {np.max(np.abs(residual)):.4f}")
print(f"  ratio std(S_emp)/std(residual): "
      f"{np.std(S_emp_smooth)/np.std(residual):.4f} "
      f"(>1 means S_arch explains the variance)")
print()

# Per-band analysis
print("Per-band statistics:")
print(f"  {'T_lo':>8s} {'T_hi':>8s} {'corr':>8s} {'std S_emp':>10s} {'std S_arch':>11s} {'std resid':>10s}")
band_edges = [15, 100, 250, 500, 1000, 1500, 2000, 2500]
band_results = []
for i in range(len(band_edges) - 1):
    T_lo, T_hi = band_edges[i], band_edges[i + 1]
    mask = (T_grid >= T_lo) & (T_grid < T_hi)
    if np.sum(mask) < 10:
        continue
    Se = S_emp_smooth[mask]
    Sa = S_arch_vals[mask]
    res = Se - Sa
    band_corr = np.corrcoef(Se, Sa)[0, 1]
    print(f"  {T_lo:>8.0f} {T_hi:>8.0f} {band_corr:>8.4f} {np.std(Se):>10.4f} "
          f"{np.std(Sa):>11.4f} {np.std(res):>10.4f}")
    band_results.append({
        'T_lo': T_lo, 'T_hi': T_hi,
        'correlation': float(band_corr),
        'std_S_emp': float(np.std(Se)),
        'std_S_arch': float(np.std(Sa)),
        'std_residual': float(np.std(res)),
    })

print()

# ----------------------------------------------------------------------
# Cutoff convergence: how does S_arch depend on prime cutoff?
# ----------------------------------------------------------------------

print("Convergence of S_arch with prime cutoff:")
test_T_grid = T_grid[::100]
cutoffs = [10, 50, 100, 500, 1000, 5000, len(primes)]
cutoff_corrs = []
for cut in cutoffs:
    Sa_cut = S_arch(test_T_grid, prime_cutoff=cut)
    Se_at_grid = S_emp_smooth[::100]
    if len(Se_at_grid) != len(Sa_cut):
        continue
    c = np.corrcoef(Se_at_grid, Sa_cut)[0, 1]
    print(f"  primes ≤ p_{cut}={primes[cut-1]:.0f}: corr = {c:.4f}, "
          f"std(S_arch)={np.std(Sa_cut):.4f}")
    cutoff_corrs.append({'cutoff': int(cut),
                         'p_max': float(primes[cut-1]),
                         'correlation': float(c),
                         'std_S_arch': float(np.std(Sa_cut))})
print()

# ----------------------------------------------------------------------
# Save report
# ----------------------------------------------------------------------

report = {
    'description': 'Paper 39 S(T) sub-leading oscillation test',
    'n_zeros': len(zeros),
    'T_grid_size': len(T_grid),
    'T_range': [float(T_grid[0]), float(T_grid[-1])],
    'n_primes': len(primes),
    'p_max': float(primes[-1]),
    'overall_correlation_raw': float(correlation),
    'overall_correlation_smoothed': float(corr_smoothed),
    'residual_smoothed_stats': {
        'mean': float(np.mean(residual)),
        'std': float(np.std(residual)),
        'max_abs': float(np.max(np.abs(residual))),
        'variance_ratio': float(np.std(S_emp_smooth) / np.std(residual)),
    },
    'band_correlations': band_results,
    'cutoff_convergence': cutoff_corrs,
}

# Save grids for figure
np.savez(os.path.join(OUT, "paper39_S_T_grids.npz"),
         T=T_grid,
         S_emp=S_emp_vals,
         S_emp_smooth=S_emp_smooth,
         S_arch=S_arch_vals)

with open(os.path.join(OUT, "paper39_S_T_results.json"), 'w') as f:
    json.dump(report, f, indent=2)
print(f"✓ wrote paper39_S_T_results.json + paper39_S_T_grids.npz")

# ----------------------------------------------------------------------
print()
print("=" * 72)
print("INTERPRETATION")
print("=" * 72)
print(f"""
The architecture's prediction
  S_arch(T) = -(1/π) Σ_p (1/√p) sin(T log p)
is the Hilbert-transform partner of its own drive function
  D(t) = Σ_p (1/√p) cos(t log p)
arising from log ζ(1/2 + iT) ≈ Σ_p (1/√p) e^{{-iT log p}}.

S_emp(T) (smoothed) has Pearson correlation {corr_smoothed:.4f} with S_arch(T).
Residual variance = {np.std(residual)/np.std(S_emp_smooth)*100:.1f}% of S_emp variance.

If correlation > 0.9: the architectural prediction for the oscillating
sub-leading term is empirically supported. This goes substantially beyond
the smooth-term agreement of Paper 39 v1 — the architecture predicts the
*specific* oscillation pattern of S(T), not just its average density.

If correlation < 0.5: the simple log-prime sum is insufficient; higher-
order corrections from the Euler product, or sub-leading architectural
mechanisms, would be needed.

The cutoff convergence test shows how many primes the prediction needs
to reproduce S_emp(T). A small cutoff sufficing means the architecture's
prediction is robust under truncation; needing many primes means the
prediction is sensitive to the tail of the prime-density modes.
""")
