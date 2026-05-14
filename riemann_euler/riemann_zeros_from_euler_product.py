#!/usr/bin/env python3
"""
riemann_zeros_from_euler_product.py

Predict non-trivial Riemann zero positions γ_n by inverting the truncated
Backlund formula

    N(T) = θ(T)/π + 1 + S(T)

with the oscillating term S(T) computed from the truncated Euler product

    S(T) ≈ -(1/π) Σ_{p ≤ P_max} Σ_{k=1}^{k_max} (p^{-k/2}/k) sin(k T log p)

Each predicted γ_n^pred is the root of  N(T) - (n - 1/2) = 0  found via
Brent's method. Compared to cached γ_n from mpmath.zetazero, the
truncation error |γ_n^pred - γ_n| measures how well the truncated
Euler product reconstructs the zero positions.

Four diagnostics:

    [1]  P_max convergence sweep at k_max ∈ {1, 2}
    [2]  k_max sweep at fixed P_max = 10^5
    [3]  asymptotic θ vs exact θ comparison at low n (n = 1..30)
    [4]  headline (P_max=10^5, k_max=2): full 2000-zero error table
         per-band + percentiles

Outputs:
    - euler_product_convergence_results.json
    - euler_product_convergence_plots.png

Dependencies: numpy, scipy, sympy, mpmath, matplotlib.
"""
from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from sympy import primerange
import mpmath
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

mpmath.mp.dps = 30

HERE = Path(__file__).resolve().parent
CACHE_CANDIDATES = [
    HERE / "first_2000_zeros.npz",
    HERE.parent / "Paper 39" / "first_2000_zeros.npz",
]
OUT_JSON = HERE / "euler_product_convergence_results.json"
OUT_PLOTS = HERE / "euler_product_convergence_plots.png"


# =================================================================
# Smooth count term:  N_smooth(T) = θ(T)/π + 1
# =================================================================

def N_smooth_asymp(T):
    """Asymptotic Riemann-Siegel smooth count: (T/2π) log(T/2πe) + 7/8."""
    T = np.asarray(T, dtype=float)
    return (T / (2 * np.pi)) * np.log(T / (2 * np.pi * np.e)) + 7 / 8


def N_smooth_exact_scalar(T):
    """Exact θ(T)/π + 1 via mpmath.siegeltheta (continuous θ, no winding bug)."""
    theta = float(mpmath.siegeltheta(mpmath.mpf(T)))
    return theta / np.pi + 1


def N_smooth_exact(T):
    """Vectorised exact smooth count via mpmath. ~1 ms per point."""
    T_arr = np.atleast_1d(T).astype(float)
    out = np.empty(len(T_arr), dtype=float)
    for i, t in enumerate(T_arr):
        out[i] = N_smooth_exact_scalar(t)
    if np.isscalar(T):
        return float(out[0])
    return out


# =================================================================
# Oscillating term: S(T) from truncated Euler product
# =================================================================

def precompute_primes(P_max):
    """Return (primes, log_p, inv_sqrt_p) for p in [2, P_max]."""
    primes = np.array(list(primerange(2, P_max + 1)), dtype=float)
    log_p = np.log(primes)
    inv_sqrt_p = 1.0 / np.sqrt(primes)
    return primes, log_p, inv_sqrt_p


def S_arch(T, log_p, inv_sqrt_p, k_max=2):
    """
    S(T) = -(1/π) Σ_p Σ_{k=1..k_max} (p^{-k/2}/k) sin(k T log p)

    Vectorised over T (array or scalar input).
    """
    T = np.atleast_1d(T).astype(float)
    total = np.zeros(len(T))
    for k in range(1, k_max + 1):
        coef_p = (inv_sqrt_p ** k) / k                   # (n_P,)
        phase = (k * T[:, None]) * log_p[None, :]        # (n_T, n_P)
        total += np.sum(coef_p[None, :] * np.sin(phase), axis=1)
    return -total / np.pi


def N_arch_scalar(T, log_p, inv_sqrt_p, k_max=2, use_exact_smooth=False):
    """Single-point N_arch — used inside Brent's method."""
    if use_exact_smooth:
        smooth = N_smooth_exact_scalar(T)
    else:
        smooth = float(N_smooth_asymp(np.array([T]))[0])
    osc = float(S_arch(np.array([T]), log_p, inv_sqrt_p, k_max=k_max)[0])
    return smooth + osc


# =================================================================
# Brent inversion: find T_n^pred such that N_arch(T_n) = n - 1/2
# =================================================================

def predict_T_brent(n, gamma_seed, log_p, inv_sqrt_p, k_max=2,
                    use_exact_smooth=False, bracket_halfwidth=1.5):
    """
    Find T such that  N_arch(T) = n - 1/2  via Brent's method.

    Bracketed around the cached γ_n. If the initial bracket doesn't
    sign-change, widen until it does (or fail).
    """
    target = float(n) - 0.5

    def f(T):
        return N_arch_scalar(T, log_p, inv_sqrt_p, k_max=k_max,
                              use_exact_smooth=use_exact_smooth) - target

    half = bracket_halfwidth
    for _ in range(6):
        T_lo = gamma_seed - half
        T_hi = gamma_seed + half
        f_lo = f(T_lo)
        f_hi = f(T_hi)
        if f_lo * f_hi < 0:
            return brentq(f, T_lo, T_hi, xtol=1e-9)
        half *= 2
    raise RuntimeError(
        f"predict_T_brent: no sign change in bracket for n={n}, "
        f"γ_seed={gamma_seed:.4f}, half={half/2:.2f}"
    )


def brent_errors(gammas, log_p, inv_sqrt_p, k_max=2,
                 use_exact_smooth=False, n_min=1):
    """
    Brent-invert N_arch(T_n) = n - 1/2 for every n in [n_min, len(gammas)].
    Returns (T_pred_array, abs_errors_array) of length len(gammas).
    For n < n_min, NaN entries.
    """
    T_pred = np.full(len(gammas), np.nan)
    for idx, gamma in enumerate(gammas):
        n = idx + 1
        if n < n_min:
            continue
        try:
            T_pred[idx] = predict_T_brent(
                n, float(gamma), log_p, inv_sqrt_p, k_max=k_max,
                use_exact_smooth=use_exact_smooth,
            )
        except Exception:
            T_pred[idx] = np.nan
    abs_err = np.abs(T_pred - gammas)
    return T_pred, abs_err


# =================================================================
# Statistics helpers
# =================================================================

def stat_dict(errors):
    e = np.asarray(errors)
    e = e[~np.isnan(e)]
    if len(e) == 0:
        return {"n": 0}
    return {
        "n": int(len(e)),
        "median": float(np.median(e)),
        "mean": float(np.mean(e)),
        "std": float(np.std(e)),
        "max": float(np.max(e)),
        "q90": float(np.percentile(e, 90)),
        "q99": float(np.percentile(e, 99)),
    }


# =================================================================
# Analyses
# =================================================================

def run_p_max_sweep(gammas, p_max_list, k_max_list=(1, 2), n_min=10):
    """For each (P_max, k_max), compute |Δγ| stats over n ≥ n_min."""
    n_arr = np.arange(1, len(gammas) + 1)
    mask = n_arr >= n_min
    out = {}
    for k_max in k_max_list:
        print(f"  k_max = {k_max}:")
        rows = []
        for P_max in p_max_list:
            t0 = time.time()
            primes, log_p, inv_sqrt_p = precompute_primes(P_max)
            _, abs_err = brent_errors(gammas, log_p, inv_sqrt_p, k_max=k_max,
                                       n_min=n_min)
            dt = time.time() - t0
            s = stat_dict(abs_err[mask])
            s.update({"P_max": int(P_max), "n_primes": int(len(primes)),
                      "k_max": int(k_max), "n_min": int(n_min),
                      "runtime_s": dt})
            rows.append(s)
            print(f"    P_max={P_max:>8d} ({len(primes):>6d} primes): "
                  f"median={s['median']:.6f}  max={s['max']:.4f}  "
                  f"q90={s['q90']:.4f}  runtime={dt:.1f}s")
        out[int(k_max)] = rows
    return out


def run_k_max_sweep(gammas, P_max=10**5, k_max_list=(1, 2, 3, 4), n_min=10):
    primes, log_p, inv_sqrt_p = precompute_primes(P_max)
    mask = np.arange(1, len(gammas) + 1) >= n_min
    rows = []
    for k_max in k_max_list:
        t0 = time.time()
        _, abs_err = brent_errors(gammas, log_p, inv_sqrt_p, k_max=k_max,
                                   n_min=n_min)
        dt = time.time() - t0
        s = stat_dict(abs_err[mask])
        s.update({"P_max": int(P_max), "k_max": int(k_max),
                  "n_min": int(n_min), "runtime_s": dt})
        rows.append(s)
        print(f"  k_max={k_max}: median={s['median']:.6f}  "
              f"max={s['max']:.4f}  q90={s['q90']:.4f}  runtime={dt:.1f}s")
    return rows


def run_smooth_comparison(gammas, P_max=10**5, k_max=2, n_low=30):
    """Compare asymp θ vs exact θ (siegeltheta) for n = 1..n_low."""
    primes, log_p, inv_sqrt_p = precompute_primes(P_max)
    low_gammas = gammas[:n_low]

    print(f"  asymp θ inversion (n=1..{n_low}) ...", end=" ", flush=True)
    t0 = time.time()
    _, abs_asymp = brent_errors(low_gammas, log_p, inv_sqrt_p, k_max=k_max,
                                use_exact_smooth=False, n_min=1)
    print(f"{time.time()-t0:.1f}s")

    print(f"  exact θ inversion (n=1..{n_low}, mpmath.siegeltheta) ...",
          end=" ", flush=True)
    t0 = time.time()
    _, abs_exact = brent_errors(low_gammas, log_p, inv_sqrt_p, k_max=k_max,
                                use_exact_smooth=True, n_min=1)
    print(f"{time.time()-t0:.1f}s")

    rows = []
    for i in range(n_low):
        rows.append({
            "n": i + 1,
            "gamma": float(low_gammas[i]),
            "err_asymp": float(abs_asymp[i]),
            "err_exact": float(abs_exact[i]),
        })
    return {
        "n_low": int(n_low),
        "rows": rows,
        "median_asymp": float(np.nanmedian(abs_asymp)),
        "median_exact": float(np.nanmedian(abs_exact)),
        "max_asymp": float(np.nanmax(abs_asymp)),
        "max_exact": float(np.nanmax(abs_exact)),
    }


def run_headline(gammas, P_max=10**5, k_max=2, n_min=10):
    """Full headline statistics: 2000-zero error table + per-band."""
    primes, log_p, inv_sqrt_p = precompute_primes(P_max)
    print(f"  Brent inversion for n = {n_min}..{len(gammas)} "
          f"at (P_max={P_max}, k_max={k_max}) ...", end=" ", flush=True)
    t0 = time.time()
    T_pred, abs_err = brent_errors(gammas, log_p, inv_sqrt_p, k_max=k_max,
                                    n_min=n_min)
    print(f"{time.time()-t0:.1f}s")

    n_arr = np.arange(1, len(gammas) + 1)
    mask = n_arr >= n_min

    bands = [(10, 100), (100, 250), (250, 500), (500, 1000),
             (1000, 1500), (1500, 2000)]
    band_results = []
    for lo, hi in bands:
        m = (n_arr >= lo) & (n_arr < hi)
        if np.sum(m) < 5:
            continue
        s = stat_dict(abs_err[m])
        s.update({"n_lo": int(lo), "n_hi": int(hi)})
        band_results.append(s)

    return {
        "P_max": int(P_max),
        "k_max": int(k_max),
        "n_min": int(n_min),
        "n_zeros_tested": int(np.sum(mask)),
        **{f"headline_{k}": v for k, v in stat_dict(abs_err[mask]).items()},
        "bands": band_results,
    }, T_pred, abs_err


# =================================================================
# Plots
# =================================================================

def make_plots(p_max_sweep, headline, smooth_cmp, abs_err_headline,
                gammas, convergence_fits=None):
    fig, axes = plt.subplots(2, 2, figsize=(12, 9))

    # (1) P_max convergence with power-law overlay
    ax = axes[0, 0]
    colors = {1: "C0", 2: "C1", 3: "C2", 4: "C3"}
    for k_max, rows in p_max_sweep.items():
        P_vals = np.array([r["P_max"] for r in rows], dtype=float)
        med = np.array([r["median"] for r in rows], dtype=float)
        c = colors.get(int(k_max), "k")
        ax.loglog(P_vals, med, "o", color=c,
                   label=f"$k_{{\\max}} = {k_max}$ (data)")
        if convergence_fits and int(k_max) in convergence_fits:
            f = convergence_fits[int(k_max)]
            slope = f["power_law_slope"]
            inter = f["power_law_intercept"]
            P_fine = np.logspace(np.log10(P_vals.min()),
                                  np.log10(P_vals.max()), 100)
            fit = np.exp(inter) * P_fine ** slope
            ax.loglog(P_fine, fit, "--", color=c, alpha=0.6,
                       label=rf"$k_{{\max}}={k_max}$ fit: $P^{{{slope:+.3f}}}$")
    ax.set_xlabel(r"$P_{\max}$ (prime cutoff)")
    ax.set_ylabel(r"median $|\gamma_n^{\rm pred} - \gamma_n|$  ($n \geq 10$)")
    ax.set_title("Convergence with prime cutoff")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=8)

    # (2) Error distribution at headline
    ax = axes[0, 1]
    n_arr = np.arange(1, len(gammas) + 1)
    errs_n10 = abs_err_headline[n_arr >= 10]
    errs_n10 = errs_n10[~np.isnan(errs_n10)]
    ax.hist(errs_n10, bins=40, edgecolor="black", alpha=0.7)
    med = np.median(errs_n10)
    ax.axvline(med, color="red", linestyle="--",
                label=f"median = {med:.4f}")
    ax.set_xlabel(r"$|\gamma_n^{\rm pred} - \gamma_n|$")
    ax.set_ylabel("count")
    ax.set_title(rf"Error distribution ($P_{{\max}}=10^5$, $k_{{\max}}=2$, "
                  rf"$n \geq 10$, N={len(errs_n10)})")
    ax.legend()

    # (3) Per-band
    ax = axes[1, 0]
    if headline["bands"]:
        centers = [(b["n_lo"] + b["n_hi"]) / 2 for b in headline["bands"]]
        meds = [b["median"] for b in headline["bands"]]
        q90s = [b["q90"] for b in headline["bands"]]
        maxes = [b["max"] for b in headline["bands"]]
        ax.semilogy(centers, meds, "o-", label="median")
        ax.semilogy(centers, q90s, "s--", label="90th percentile")
        ax.semilogy(centers, maxes, "^:", label="max", alpha=0.5)
    ax.set_xlabel(r"zero index $n$")
    ax.set_ylabel(r"$|\gamma_n^{\rm pred} - \gamma_n|$")
    ax.set_title("Error vs zero index (per band)")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend()

    # (4) Smooth comparison at low n
    ax = axes[1, 1]
    rows = smooth_cmp["rows"]
    ns = [r["n"] for r in rows]
    ax.semilogy(ns, [r["err_asymp"] for r in rows], "o-",
                 label=r"asymptotic $\theta$", alpha=0.7)
    ax.semilogy(ns, [r["err_exact"] for r in rows], "s-",
                 label=r"exact $\theta$ (mpmath.siegeltheta)", alpha=0.7)
    ax.set_xlabel(r"zero index $n$ (low)")
    ax.set_ylabel(r"$|\gamma_n^{\rm pred} - \gamma_n|$")
    ax.set_title("Asymptotic vs exact smooth count, low n")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend()

    plt.tight_layout()
    plt.savefig(OUT_PLOTS, dpi=150)
    print(f"  plots saved: {OUT_PLOTS}")


# =================================================================
# Main
# =================================================================

def main():
    print("=" * 72)
    print("riemann_zeros_from_euler_product.py")
    print("=" * 72)
    print()

    cache = next((c for c in CACHE_CANDIDATES if c.exists()), None)
    if cache is None:
        raise FileNotFoundError(
            "first_2000_zeros.npz not found. Checked:\n  "
            + "\n  ".join(str(c) for c in CACHE_CANDIDATES)
        )
    print(f"Cache:    {cache}")
    data = np.load(cache)
    gammas = data["gamma"].astype(float)
    print(f"  loaded {len(gammas)} zeros, γ ∈ [{gammas[0]:.4f}, {gammas[-1]:.4f}]")
    print(f"Output:   {OUT_JSON}")
    print(f"          {OUT_PLOTS}")
    print()

    overall_t0 = time.time()

    # === [1] P_max convergence sweep =============================
    print("=" * 72)
    print("[1/4] P_max convergence sweep  (Brent inversion per zero)")
    print("=" * 72)
    p_max_list = [10, 30, 100, 300, 1000, 3000, 10000, 30000,
                   100000, 300000, 1000000]
    p_max_sweep = run_p_max_sweep(gammas, p_max_list, k_max_list=(1, 2))
    print()

    # === [2] k_max sweep =========================================
    print("=" * 72)
    print("[2/4] k_max sweep at P_max = 10^5")
    print("=" * 72)
    k_max_sweep = run_k_max_sweep(gammas, P_max=10**5,
                                    k_max_list=(1, 2, 3, 4))
    print()

    # === [3] Smooth comparison ===================================
    print("=" * 72)
    print("[3/4] asymp θ vs exact θ at low n (n = 1..30)")
    print("=" * 72)
    smooth_cmp = run_smooth_comparison(gammas, P_max=10**5, k_max=2, n_low=30)
    print(f"  median |Δγ| (n=1..30):")
    print(f"    asymp θ: {smooth_cmp['median_asymp']:.6f}  "
          f"(max {smooth_cmp['max_asymp']:.4f})")
    print(f"    exact θ: {smooth_cmp['median_exact']:.6f}  "
          f"(max {smooth_cmp['max_exact']:.4f})")
    print()

    # === [4] Headline + per-band =================================
    print("=" * 72)
    print("[4/4] Headline (P_max=10^5, k_max=2), per-band statistics")
    print("=" * 72)
    headline, T_pred_headline, abs_err_headline = run_headline(
        gammas, P_max=10**5, k_max=2, n_min=10
    )
    print()
    print(f"  headline (P_max=10^5, k_max=2, n ≥ 10):")
    print(f"    n tested    = {headline['n_zeros_tested']}")
    print(f"    median |Δγ| = {headline['headline_median']:.6f}")
    print(f"    mean |Δγ|   = {headline['headline_mean']:.6f}")
    print(f"    90th %      = {headline['headline_q90']:.6f}")
    print(f"    99th %      = {headline['headline_q99']:.6f}")
    print(f"    max         = {headline['headline_max']:.6f}")
    print()
    print("  per-band:")
    for b in headline["bands"]:
        print(f"    n ∈ [{b['n_lo']:>4d}, {b['n_hi']:>4d}): "
              f"N={b['n']:>4d}  median={b['median']:.6f}  "
              f"q90={b['q90']:.6f}  max={b['max']:.4f}")
    print()

    print(f"Total runtime: {time.time() - overall_t0:.1f}s")
    print()

    # === Convergence-rate fits (power-law and log-log-linear) =====
    print("=" * 72)
    print("Convergence-rate fits to median |Δγ| vs P_max")
    print("=" * 72)
    convergence_fits = {}
    for k_max, rows in p_max_sweep.items():
        P = np.array([r["P_max"] for r in rows], dtype=float)
        med = np.array([r["median"] for r in rows], dtype=float)
        # Power law: log(median) = a + b * log(P) → slope b
        slope_pl, intercept_pl = np.polyfit(np.log(P), np.log(med), 1)
        # log-log-linear: log(median) = a + b * log(log(P))
        # require P > 2 for log log
        m = P > 2
        slope_ll, intercept_ll = np.polyfit(np.log(np.log(P[m])),
                                             np.log(med[m]), 1)
        convergence_fits[int(k_max)] = {
            "power_law_slope": float(slope_pl),
            "power_law_intercept": float(intercept_pl),
            "loglog_slope": float(slope_ll),
            "loglog_intercept": float(intercept_ll),
        }
        print(f"  k_max={k_max}:")
        print(f"    power law: median ≈ {np.exp(intercept_pl):.3f} · "
              f"P_max^({slope_pl:+.4f})")
        print(f"    log-log:   median ≈ {np.exp(intercept_ll):.3f} · "
              f"log(P_max)^({slope_ll:+.4f})")
    print()

    # === Save JSON ===============================================
    results = {
        "metadata": {
            "n_zeros": int(len(gammas)),
            "gamma_min": float(gammas[0]),
            "gamma_max": float(gammas[-1]),
            "mpmath_dps": int(mpmath.mp.dps),
        },
        "p_max_sweep": {str(k): v for k, v in p_max_sweep.items()},
        "k_max_sweep": k_max_sweep,
        "smooth_comparison": smooth_cmp,
        "headline": headline,
        "convergence_fits": convergence_fits,
    }
    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2)
    print(f"JSON saved:   {OUT_JSON}")

    # === Plots ===================================================
    make_plots(p_max_sweep, headline, smooth_cmp, abs_err_headline, gammas,
                convergence_fits=convergence_fits)
    print()
    print("Done.")


if __name__ == "__main__":
    main()
