#!/usr/bin/env python3
"""
make_fig6_prime_classification.py

Paper 41 Figure 6: Prime classification for the Selberg trace formula
on X(7) = ℍ/Γ(7).

For each rational prime p, shows:
  - its residue class mod 7
  - its Frobenius type in ℚ(ζ_7)^+ (split / inert / ramified)
  - the number of primitive Γ(7) orbits above p
  - the orbit length contribution to the Selberg sum

Visualises §5.3's prime-orbit correspondence and clarifies why the Selberg
sum on Γ(7) naturally produces the Dedekind zeta ζ_{ℚ(ζ_7)^+} rather than
classical ζ — the gap that the S₃-projection of Appendix C closes.
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from sympy import primerange

HERE = Path(__file__).resolve().parent
OUT = HERE / "fig6_prime_classification.png"

# Generate first 30 primes (excluding 2 wouldn't help — we include all)
primes = list(primerange(2, 130))[:30]

# Classify each
def classify(p):
    if p == 7:
        return "ramified", "#888888", "1 orbit, length log 7"
    r = p % 7
    if r in (1, 6):
        return "split", "#1F8C2C", "3 orbits, each length log p"
    else:
        return "inert", "#8C1F1F", "1 orbit, length 3·log p"

records = [(p, p % 7, *classify(p)) for p in primes]

# Counts
n_split   = sum(1 for r in records if r[2] == "split")
n_inert   = sum(1 for r in records if r[2] == "inert")
n_ramif   = sum(1 for r in records if r[2] == "ramified")

# Plot setup
fig, axes = plt.subplots(2, 1, figsize=(13, 7),
                          gridspec_kw={"height_ratios": [1, 2]})

# ---- Top panel: legend + density summary -------------------------
ax = axes[0]
ax.axis("off")
ax.set_xlim(0, 13)
ax.set_ylim(0, 3)

ax.text(6.5, 2.6,
        r"Frobenius classification of rational primes $p \neq 7$ in $\mathbb{Q}(\zeta_7)^+$",
        ha="center", va="center", fontsize=14, fontweight="bold")

ax.text(6.5, 2.0,
        r"Each prime determines (a) the number of primitive $\Gamma(7)$ orbits above $p$ "
        r"and (b) the orbit length contributing to the Selberg sum.",
        ha="center", va="center", fontsize=10, style="italic", color="#444")

# Legend boxes
legends = [
    (1.5, "#1F8C2C", "split",
     r"$p \equiv \pm 1 \,(\mathrm{mod}\ 7)$",
     r"three orbits each of length $\log p$",
     r"density $1/3$ (Chebotarev)"),
    (5.5, "#8C1F1F", "inert",
     r"$p \equiv 2, 3, 4, 5 \,(\mathrm{mod}\ 7)$",
     r"one orbit of length $3 \log p$",
     r"density $2/3$ (Chebotarev)"),
    (9.7, "#888888", "ramified",
     r"$p = 7$",
     r"one orbit of length $\log 7$",
     r"single ramified prime"),
]
for (cx, color, label, mod_cond, orbit_info, density) in legends:
    rect = plt.Rectangle((cx - 1.4, 0.5), 2.8, 0.95,
                           facecolor=color, alpha=0.25, edgecolor=color,
                           linewidth=1.6)
    ax.add_patch(rect)
    ax.text(cx, 1.30, label, ha="center", va="center",
            fontsize=12, fontweight="bold", color=color)
    ax.text(cx, 1.00, mod_cond, ha="center", va="center",
            fontsize=9, color="#222")
    ax.text(cx, 0.79, orbit_info, ha="center", va="center",
            fontsize=8, color="#444", style="italic")
    ax.text(cx, 0.60, density, ha="center", va="center",
            fontsize=8, color="#666", style="italic")

ax.text(12.6, 0.95,
        f"first 30 primes:\n"
        f"{n_split} split  /  {n_inert} inert  /  {n_ramif} ramified",
        ha="center", va="center", fontsize=9, color="#222",
        bbox=dict(boxstyle="round,pad=0.4", facecolor="white",
                   edgecolor="#666"))

# ---- Bottom panel: per-prime bar showing residue class -----------
ax = axes[1]

# Per-prime info: place at integer x positions
xs = np.arange(len(primes))
colors = [r[3] for r in records]
resids = [r[1] for r in records]

# Bars representing residue class (1..6) height
heights = []
for r in resids:
    heights.append(r)

bars = ax.bar(xs, heights, color=colors, edgecolor="#222", linewidth=0.5,
                alpha=0.85)

# Label each bar with the prime
for i, (p, _, _, _, _) in enumerate(records):
    ax.text(i, heights[i] + 0.2, str(p),
            ha="center", va="bottom", fontsize=8.5, fontweight="bold")
    # Class type letter
    type_letter = {"split": "S", "inert": "I", "ramified": "R"}[records[i][2]]
    ax.text(i, heights[i] / 2, type_letter,
            ha="center", va="center", fontsize=9, color="white",
            fontweight="bold")

ax.set_xticks(xs)
ax.set_xticklabels([str(p) for p in primes], fontsize=8, rotation=45)
ax.set_yticks([1, 2, 3, 4, 5, 6])
ax.set_yticklabels([r"$1$", r"$2$", r"$3$", r"$4$", r"$5$", r"$6$"])
ax.set_ylabel(r"$p\, \mathrm{mod}\, 7$", fontsize=11)
ax.set_xlabel("prime $p$", fontsize=11)
ax.set_ylim(0, 7.5)
ax.grid(axis="y", alpha=0.3, linestyle="--")

# Horizontal lines marking the {1, 6} = split split boundary
ax.axhline(1, color="#1F8C2C", linewidth=0.8, alpha=0.4, linestyle="--")
ax.axhline(6, color="#1F8C2C", linewidth=0.8, alpha=0.4, linestyle="--")
ax.text(len(primes) - 0.5, 1.0, "split: 1, 6", fontsize=8,
        color="#1F8C2C", va="center", ha="left")

ax.set_title(
    r"Per-prime residue class and Frobenius type "
    r"(S = split, I = inert, R = ramified)",
    fontsize=11, pad=10,
)

plt.tight_layout()
plt.savefig(OUT, dpi=200, bbox_inches="tight")
print(f"Saved: {OUT}")
print(f"  split primes (first 30): {n_split}")
print(f"  inert primes (first 30): {n_inert}")
print(f"  ramified (p=7):          {n_ramif}")
