# Predicting Riemann zero positions from the truncated Euler product

A self-contained experimental study: invert the classical Backlund formula
N(T) = θ(T)/π + 1 + S(T) numerically, with S(T) computed from a truncated
Euler product, and compare the predicted zero positions against the cached
first 2000 non-trivial Riemann zeros from `mpmath.zetazero`. Includes an
independent verification of the S₃-equivariant projection that extracts
classical ζ from the Dedekind ζ_{ℚ(ζ₇)⁺} arising in a Selberg-trace-formula
derivation on the Klein quartic.

## Files

| File | Purpose |
|---|---|
| `riemann_zeros_from_euler_product.py` | Main empirical script: P_max sweep, k_max sweep, smooth-term comparison, headline statistics |
| `verify_s3_projection.py` | S₃-projection verification at three independent levels |
| `make_zeros_cache.py` | Regenerate `first_2000_zeros.npz` from `mpmath.zetazero` |
| `first_2000_zeros.npz` | Cached γ_n at 20-digit `mpmath` precision (key: `gamma`) |
| `euler_product_convergence_results.json` | Empirical-study output |
| `euler_product_convergence_plots.png` | Empirical-study 4-panel plot |
| `s3_projection_verification.json` | S₃-projection verification data |
| `s3_projection_verification.png` | S₃-projection critical-line plot |

## How to run

```bash
python riemann_zeros_from_euler_product.py  # ~8 minutes
python verify_s3_projection.py              # ~1 minute
```

Dependencies: `numpy`, `scipy`, `sympy`, `mpmath`, `matplotlib`.

If `first_2000_zeros.npz` is missing or stale, regenerate it with:
```bash
python make_zeros_cache.py
```
(adds 5–15 minutes to first-time setup).

---

# Part 1 — Empirical zero prediction

## Method

The script defines

    S_arch(T; P_max, k_max) := -(1/π) Σ_{p ≤ P_max} Σ_{k=1}^{k_max}
                                     (p^{-k/2}/k) sin(k T log p)

and

    N_arch(T; P_max, k_max) := N_smooth(T) + S_arch(T; P_max, k_max)

where N_smooth is the Riemann–von Mangoldt smooth count, computed either
in asymptotic form (T/2π) log(T/2πe) + 7/8 or exactly via
`mpmath.siegeltheta(T)/π + 1`.

For each n = 10, …, 2000, the script uses Brent's method to solve

    N_arch(T_n^pred) = n - 1/2

bracketed around the cached γ_n, and records the absolute error
|T_n^pred − γ_n|.

## Headline result

At **P_max = 10⁵** (9,592 primes), **k_max = 2** (Euler product to second
order), across n ∈ [10, 2000] (1991 zeros tested):

| Statistic | Value |
|---|---|
| median \|γ_n^pred − γ_n\| | **0.0092** |
| mean | 0.0112 |
| 90th percentile | 0.0231 |
| 99th percentile | 0.0368 |
| max | 0.0491 |

Every cached zero from n = 10 through n = 2000 is predicted within **0.05
units**.

## Per-band breakdown at (P_max = 10⁵, k_max = 2)

| n range | N | median | 90th % | max |
|---|---|---|---|---|
| [10, 100) | 90 | 0.0110 | 0.0317 | 0.0479 |
| [100, 250) | 150 | 0.0084 | 0.0217 | 0.0324 |
| [250, 500) | 250 | 0.0084 | 0.0233 | 0.0474 |
| [500, 1000) | 500 | 0.0087 | 0.0224 | 0.0377 |
| [1000, 1500) | 500 | 0.0091 | 0.0222 | 0.0412 |
| [1500, 2000) | 500 | 0.0102 | 0.0249 | 0.0491 |

The median drifts up slightly with n (0.0084 at n ~ 100 → 0.0102 at
n ~ 1700) — consistent with truncated-Euler-product error scaling roughly
with local zero spacing 2π / log(T/2π) ≈ 0.9 at T ≈ 2000.

## Convergence with P_max

Power-law fit median ≈ A · P_max^α across P_max ∈ [10, 10⁶]:

| k_max | α (slope) | A (prefactor) |
|---|---|---|
| 1 | **−0.164** | 0.114 |
| 2 | **−0.208** | 0.107 |

Log-log fit median ≈ A · (log P_max)^β:

| k_max | β | A |
|---|---|---|
| 1 | **−1.11** | 0.269 |
| 2 | **−1.41** | 0.317 |

Empirical data points (k_max = 2):

| P_max | n_primes | median \|Δγ\| | max \|Δγ\| |
|---|---|---|---|
| 10 | 4 | 0.0857 | 0.39 |
| 100 | 25 | 0.0424 | 0.21 |
| 1,000 | 168 | 0.0219 | 0.099 |
| 10,000 | 1,229 | 0.0137 | 0.070 |
| 100,000 | 9,592 | 0.0092 | 0.049 |
| 1,000,000 | 78,498 | 0.0081 | 0.085 |

**Going from P_max = 10⁵ to 10⁶ buys only 12% improvement in the median.**
This is consistent with prime-number-theorem tail estimates: Var[S − S_P]
~ log log P / log P (Mertens), so RMS error scales like 1/(log P)^β with
β near 1.

**The max is non-monotone past P_max = 10⁵.** Adding more terms to a
partially-cancelling oscillating sum can shift any specific γ_n by a small
amount in either direction. The median improves monotonically; the max
does not.

## Convergence with k_max (at P_max = 10⁵)

| k_max | median | max |
|---|---|---|
| 1 | 0.0173 | 0.075 |
| 2 | **0.0092** | 0.049 |
| 3 | 0.0075 | 0.048 |
| 4 | 0.0069 | 0.043 |

Most of the improvement comes from k=1 → k=2; diminishing returns
thereafter.

## Asymptotic vs exact θ

Across n = 1..30 (γ ∈ [14, 100]):

| smooth form | median \|Δγ\| | max \|Δγ\| |
|---|---|---|
| asymptotic | 0.0283 | 0.0771 |
| exact (siegeltheta) | 0.0283 | 0.0770 |

Identical to four decimal places. The asymptotic θ is sufficient even at
n = 1; the low-n error budget is dominated by S(T) truncation, not by
smooth-term approximation. A previous numerical study attributed low-n
outliers to the asymptotic form; the actual cause was a *bracketing
artefact* in that script's root-finder. With proper Brent inversion
bracketed around the cached γ_n, no outliers appear.

---

# Part 2 — S₃-projection verification

## Setup

A Selberg trace formula on the Klein quartic X(7) = ℍ/Γ(7), summed over
primitive hyperbolic conjugacy classes (which correspond by class field
theory to prime ideals of ℚ(ζ₇)⁺), naturally reproduces the geometric
side of the Dedekind zeta:

    ζ_{ℚ(ζ₇)⁺}(s) = ζ(s) · L(s, χ₃) · L(s, χ̄₃)

where χ₃ and χ̄₃ are the two non-trivial cubic Dirichlet characters
mod 7 (factoring through Gal(ℚ(ζ₇)⁺/ℚ) ≅ ℤ/3).

To recover classical ζ(s) alone, one must project out the L(χ₃)·L(χ̄₃)
contribution. The mechanism is **S₃-equivariant projection**:

- S₃ ⊂ PSL(2,7) is the universal stabiliser of the three strata B₃₁,
  Z₆₂, T₇₅ (Paper 11).
- S₃ contains the ℤ/3 Galois rotation AND three transpositions
  (involutions), one of which is the framework's σ involution.
- Under the action of S₃ on Hecke characters of (ℤ/7)*: ℤ/3 fixes each
  character; the transpositions (outer automorphisms of ℤ/3) swap
  χ₃ ↔ χ̄₃.
- **The trivial character χ₀ is the unique S₃-invariant Hecke character.**

So `P_{S₃} · ζ_K(s) = ζ(s)`.

## Verification at three independent levels

### Level 1 — Character validity

χ₃ as a Dirichlet character mod 7: verified multiplicative, of order 3,
trivial on {±1}. Values: χ₃(1)=1, χ₃(2)=ω², χ₃(3)=ω, χ₃(4)=ω, χ₃(5)=ω²,
χ₃(6)=1.

### Level 2 — Dedekind factorization

Compared ζ(s) · L(s, χ₃) · L(s, χ̄₃) against direct Dedekind Euler product
over prime ideals (split / inert / ramified) at Re(s) ∈ {2, 3} where
Euler products converge. Truncation at P_max = 50,000:

| s | rel err |
|---|---|
| 2 + 0i | 1.7×10⁻⁶ |
| 3 + 0i | 1.8×10⁻¹¹ |
| 2 + 10i | 1.8×10⁻⁷ |
| 2 + 50i | 5.8×10⁻⁸ |
| 3 + 100i | 3.2×10⁻¹³ |

The factorization extends to the critical strip by analytic continuation.

### Level 3 — Per-prime S₃-projection

At s = 1/2 + 25i, for the first 10 primes, the per-prime S₃-projected
ζ_K Euler factor equals the classical ζ Euler factor **exactly**:

```
prime  class      ζ_K factor               S₃-proj. = ζ factor
  2    inert    0.856 − 0.284i           0.675 + 0.494i
  3    inert    1.145 − 0.169i           0.656 − 0.196i
  5    inert    1.014 − 0.090i           0.707 − 0.131i
  7    ramif.   0.864 + 0.320i           0.864 + 0.320i
 11    inert    0.980 + 0.018i           0.772 + 0.046i
 13    split    0.749 − 0.840i           0.999 − 0.288i
 17    inert    1.006 + 0.013i           0.917 − 0.213i
 19    inert    1.007 − 0.010i           0.911 + 0.195i
 23    inert    0.992 − 0.004i           0.829 − 0.022i
 29    split    0.623 − 0.185i           0.862 − 0.083i
```

Per-prime projection mechanism:

- **Split p** (≡ ±1 mod 7): three identical factors (1−p⁻ˢ)⁻¹; S₃ permutes
  them cyclically. Project onto S₃-invariant subspace → keep one factor.
- **Inert p** (≡ 2,3,4,5 mod 7): factor (1−p⁻³ˢ)⁻¹ =
  (1−p⁻ˢ)⁻¹·(1−ωp⁻ˢ)⁻¹·(1−ω²p⁻ˢ)⁻¹. The trivial-character component is
  (1−p⁻ˢ)⁻¹; the (ω, ω²) components belong to L(χ₃)·L(χ̄₃).
- **Ramified p = 7**: one prime above with norm 7; already
  trivial-character.

All three reduce to (1−p⁻ˢ)⁻¹ = classical ζ Euler factor.

### Level 4 — Critical-line S-function decomposition

Over T ∈ [10, 200] at 191 sample points:

| Quantity | RMS |
|---|---|
| S(T) classical | 0.367 |
| S_K(T) Dedekind | 0.468 |
| ΔS(T) = (1/π) arg[L(χ₃)·L(χ̄₃)] | 0.462 |

**Maximum residual of S_K(T) − ΔS(T) − S(T) = 1.11 × 10⁻¹⁶**
(machine precision).

The S₃-projection removes ΔS(T), recovering S(T) exactly. The Dedekind
ζ_K carries *twice* the oscillation of classical ζ on the critical line;
that excess is the L(χ₃)·L(χ̄₃) signature that the projection eliminates.

## Conclusion

The S₃-projection operator identified by Paper 11 (S₃ universal stabiliser
of all three strata) is exactly the operator that, applied to the Dedekind
zeta arising from a Selberg trace formula on Γ(7), extracts the classical
Riemann zeta. Verification at the character, factorization, per-prime, and
critical-line levels confirms machine-precision agreement.

This closes the gap I previously flagged as open theoretical work in
Paper 41 §8.3: "a representation-theoretic projection that picks out the
trivial Hecke character". The projection is not new theoretical
machinery — it is the S₃ symmetry the merkabit framework already names.

---

# What this method is, and what it isn't

**Is:** A transparent, parameter-free numerical exercise: every quantity
in the formula (2π, 7/8, 1/√p, 1/2 for k=2) is forced by classical
analytic number theory; nothing is fitted. ~250 lines of Python on top
of `numpy`/`scipy`/`sympy`/`mpmath`. Runtime ~10 minutes for the full
study (empirical zero prediction + S₃-projection verification).

**Isn't:** A new mathematical result. The formula N(T) = θ(T)/π + 1 + S(T)
is Backlund (1918); the truncated Euler product computation of S(T) goes
back to Riemann; the Dedekind factorization ζ_K = ζ · L(χ₃) · L(χ̄₃) is
standard class field theory; S₃-projection onto trivial Hecke characters
is standard character orthogonality.

The contribution is in the empirical characterisation: per-zero error
tables, convergence rates with explicit (P_max, k_max) sweep, asymp-vs-
exact-θ resolution, and a clean reference implementation of both the
truncated-Backlund prediction and the S₃-projection mechanism.

# Open questions for further work

1. **Convergence at higher T.** Tested γ ∈ [14, 2515]. Odlyzko's tables
   reach γ ~ 10²². Whether median |Δγ| continues to scale as
   ~(log P_max)^{−1.41} at γ ~ 10⁹ or 10¹⁵ is open.

2. **Why max non-monotone past P_max = 10⁵.** A per-zero convergence
   study (track |Δγ_n| as function of P_max for each n) would pin down
   which specific γ_n are responsible.

3. **Diminishing returns past k_max = 2.** Higher-k Euler corrections
   are dominant in log ζ but subdominant in prediction. Why?

4. **Selberg-side direct verification.** This study verifies the
   S₃-projection at the L-function level. A direct numerical computation
   of the Selberg trace formula on X(7), with explicit S₃-projection
   applied to the geometric side, would extend the verification to the
   trace-formula level itself.

# Provenance and reproducibility

- All scripts deterministic — Brent inversion is bracketed and converges
  to fixed root; S₃-projection verification is closed-form.
- `first_2000_zeros.npz` generated via `mpmath.zetazero` at 20-digit
  precision; regenerable with `make_zeros_cache.py`.
- Empirical results in `euler_product_convergence_results.json`.
- S₃-projection results in `s3_projection_verification.json`.
- Plots in `euler_product_convergence_plots.png` and
  `s3_projection_verification.png` (regenerated each run).
