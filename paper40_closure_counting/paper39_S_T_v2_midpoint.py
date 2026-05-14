#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Paper 39 — S(T) test v2: evaluate at midpoints between consecutive zeros.

v1 used moving-average smoothing of S_emp(T) on a dense T grid, which
killed local oscillations and gave correlation ~0.3.

v2 evaluates at T_n = (γ_n + γ_{n+1})/2 — the midpoints of consecutive
zero gaps. At each midpoint:
  S_emp(T_n) = n - N_smooth(T_n)
(no jump, since T_n is strictly between zeros). 1999 paired values for
direct correlation. This is the standard approach for evaluating S(T)
classically.

The architectural prediction:
  S_arch(T) = -(1/π) Σ_p (1/√p) sin(T log p)  + k=2 correction
"""
import os
import json
import numpy as np
from sympy import primerange

OUT = ("C:/Users/selin/OneDrive/Desktop/The merkabit workspace/"
       "Science papers/Paper 39")


# ---- Load ----
zeros = np.load(os.path.join(OUT, "first_2000_zeros.npz"))['gamma']
print(f"Loaded {len(zeros)} cached γ.")

# ---- N_smooth and S ----
def N_smooth(T):
    T = np.atleast_1d(T)
    return (T / (2 * np.pi)) * np.log(T / (2 * np.pi * np.e)) + 7 / 8


# ---- Primes ----
primes = np.array(list(primerange(2, 100001)), dtype=float)
log_primes = np.log(primes)
inv_sqrt_primes = 1.0 / np.sqrt(primes)
inv_primes = 1.0 / primes
print(f"Primes loaded: {len(primes)} primes up to {primes[-1]:.0f}")


def S_arch(T_arr, cutoff=None, with_k2=True):
    """S_arch(T) = -(1/π) [Σ_p (1/√p) sin(T log p) + (1/2) Σ_p (1/p) sin(2T log p)]"""
    T_arr = np.atleast_1d(T_arr).astype(float)
    if cutoff is None:
        cutoff = len(primes)
    lp = log_primes[:cutoff]
    isp = inv_sqrt_primes[:cutoff]
    ip = inv_primes[:cutoff]

    phase = T_arr[:, None] * lp[None, :]
    leading = np.sum(isp[None, :] * np.sin(phase), axis=1)
    if with_k2:
        phase2 = 2 * phase
        k2 = 0.5 * np.sum(ip[None, :] * np.sin(phase2), axis=1)
    else:
        k2 = 0
    return -(1.0 / np.pi) * (leading + k2)


# ---- Evaluate at midpoints between consecutive zeros ----
print()
print("Computing S_emp and S_arch at midpoints between consecutive zeros...")
T_mid = 0.5 * (zeros[:-1] + zeros[1:])  # (N-1,) midpoints
n_count = np.arange(1, len(zeros))  # n-th midpoint sits after the n-th zero

S_emp_mid = n_count - N_smooth(T_mid)
S_arch_mid = S_arch(T_mid)

print(f"  N midpoints: {len(T_mid)}")
print(f"  T range: {T_mid[0]:.4f} ... {T_mid[-1]:.4f}")
print(f"  S_emp range: [{np.min(S_emp_mid):.4f}, {np.max(S_emp_mid):.4f}]")
print(f"  S_arch range: [{np.min(S_arch_mid):.4f}, {np.max(S_arch_mid):.4f}]")
print()

# Note: S_emp at midpoint has typical value ≈ -0.5 because:
# At T just before γ_{n+1}: N(T) = n, N_smooth(T) ≈ n - 0.5 + S(T).
# So S_emp(midpoint) = n - N_smooth(midpoint) ≈ 0.5 - S(midpoint).
# Actually: N_smooth(T) classically equals θ(T)/π + 7/8, and
# N(T) = θ(T)/π + 1 + S(T). So S_emp(T) = N(T) - N_smooth(T) =
#  1 - 7/8 + S(T) = 1/8 + S(T).
# Therefore S_emp - 1/8 ≈ S(T) classical.
# Architectural S_arch is the classical S(T) prediction, so:
# S_emp - 1/8 should match S_arch.

S_emp_centered = S_emp_mid - 1/8  # remove the constant offset

print("Statistical comparison (S_emp_centered vs S_arch):")
correlation = np.corrcoef(S_emp_centered, S_arch_mid)[0, 1]
print(f"  Pearson correlation: {correlation:.4f}")
print()
print(f"  S_emp_centered:  mean={np.mean(S_emp_centered):+.4f}, "
      f"std={np.std(S_emp_centered):.4f}")
print(f"  S_arch:          mean={np.mean(S_arch_mid):+.4f}, "
      f"std={np.std(S_arch_mid):.4f}")
print()

residual = S_emp_centered - S_arch_mid
print(f"  residual std:    {np.std(residual):.4f}")
print(f"  variance explained by S_arch: "
      f"{1 - np.var(residual)/np.var(S_emp_centered):.4f}")
print()

# Per-band
print("Per-band statistics (T midpoint):")
print(f"  {'T_lo':>6s} {'T_hi':>6s} {'N':>5s} {'corr':>7s} "
      f"{'std S_emp':>10s} {'std S_arch':>11s} {'std resid':>10s} "
      f"{'var expl':>9s}")
band_edges = [10, 100, 250, 500, 1000, 1500, 2000, 2516]
band_results = []
for i in range(len(band_edges) - 1):
    lo, hi = band_edges[i], band_edges[i + 1]
    mask = (T_mid >= lo) & (T_mid < hi)
    if np.sum(mask) < 10:
        continue
    Se = S_emp_centered[mask]
    Sa = S_arch_mid[mask]
    res = Se - Sa
    c = np.corrcoef(Se, Sa)[0, 1] if np.std(Se)>0 and np.std(Sa)>0 else 0
    var_expl = 1 - np.var(res) / np.var(Se) if np.var(Se) > 0 else 0
    print(f"  {lo:>6.0f} {hi:>6.0f} {np.sum(mask):>5d} {c:>7.4f} "
          f"{np.std(Se):>10.4f} {np.std(Sa):>11.4f} {np.std(res):>10.4f} "
          f"{var_expl:>9.4f}")
    band_results.append({
        'T_lo': lo, 'T_hi': hi, 'n_midpoints': int(np.sum(mask)),
        'correlation': float(c),
        'std_S_emp': float(np.std(Se)),
        'std_S_arch': float(np.std(Sa)),
        'std_residual': float(np.std(res)),
        'variance_explained': float(var_expl),
    })
print()

# ---- Cutoff convergence ----
print("Cutoff convergence (correlation with prime cutoff):")
for cut in [10, 25, 50, 100, 250, 500, 1000, 5000, len(primes)]:
    Sa_cut = S_arch(T_mid, cutoff=cut, with_k2=True)
    c = np.corrcoef(S_emp_centered, Sa_cut)[0, 1]
    print(f"  p ≤ p_{cut} = {primes[cut-1]:.0f}: corr = {c:.4f}, "
          f"std(S_arch)={np.std(Sa_cut):.4f}")
print()

# ---- Save ----
np.savez(os.path.join(OUT, "paper39_S_T_v2_midpoint_data.npz"),
         T_mid=T_mid, S_emp_centered=S_emp_centered, S_arch_mid=S_arch_mid)

report = {
    'description': 'Paper 39 S(T) test v2 — midpoint evaluation',
    'n_midpoints': int(len(T_mid)),
    'T_range': [float(T_mid[0]), float(T_mid[-1])],
    'correlation_overall': float(correlation),
    'variance_explained_overall': float(1 - np.var(residual)/np.var(S_emp_centered)),
    'std_S_emp_centered': float(np.std(S_emp_centered)),
    'std_S_arch': float(np.std(S_arch_mid)),
    'std_residual': float(np.std(residual)),
    'band_results': band_results,
    'note': ('S_emp_centered = N_emp(T) - N_smooth(T) - 1/8 ≈ S(T) classical. '
             'The -1/8 is the constant offset because N = θ/π + 1 + S(T) '
             'while N_smooth = θ/π + 7/8.')
}
with open(os.path.join(OUT, "paper39_S_T_v2_midpoint_results.json"), 'w') as f:
    json.dump(report, f, indent=2)
print("✓ wrote paper39_S_T_v2_midpoint_results.json + _data.npz")
print()

print("=" * 72)
print("VERDICT")
print("=" * 72)
print(f"""
Correlation S_emp(midpoint) vs S_arch (log-prime sine sum, primes ≤ 10⁵):
  Pearson r = {correlation:.4f}
  Variance explained = {1 - np.var(residual)/np.var(S_emp_centered):.4f}

If r > 0.9: architecture predicts S(T) oscillation pointwise.
If 0.5 < r < 0.9: architectural framing captures most of S(T) variance
                  but with residual unexplained by leading log-prime sum.
If r < 0.5: simple log-prime sum is insufficient. Higher-order corrections
            (k=3, ...) or different drive structure needed.
""")
