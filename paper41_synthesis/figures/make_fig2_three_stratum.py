#!/usr/bin/env python3
"""
make_fig2_three_stratum.py

Paper 41 Figure 2: The S₃-invariant three-stratum decomposition of PSL(2,7).

Visualises Paper 11 [16] §2.5 Theorem 2:
    Stab(B₃₁) = Stab(Z₆₂) = Stab(T₇₅) = S₃    (universal stabiliser)
    168 = 31 + 62 + 75

The figure shows three colored regions for the strata, with element counts,
physical roles, and the S₃ universal stabiliser overlaid as a rotational
symmetry.
"""
from pathlib import Path

import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Wedge

HERE = Path(__file__).resolve().parent
OUT = HERE / "fig2_three_stratum.png"


# =================================================================
# Layout
# =================================================================

fig, ax = plt.subplots(figsize=(10, 7))
ax.set_xlim(0, 10)
ax.set_ylim(0, 7)
ax.set_aspect("equal")
ax.axis("off")

# Title
ax.text(5, 6.6, "PSL(2,7) phase space:  $168 = 31 + 62 + 75$",
        ha="center", va="center", fontsize=16, fontweight="bold")
ax.text(5, 6.15,
        r"Three strata $B_{31}$, $Z_{62}$, $T_{75}$ "
        r"simultaneously stabilised by $S_3$  (Paper 11 §2.5 Theorem 2)",
        ha="center", va="center", fontsize=11, style="italic", color="#444")

# Stratum boxes (rounded rectangles)
strata = [
    # (x_center, color_face, color_edge, label, count, role_lines)
    (1.8, "#FFF4B0", "#B8860B", r"$B_{31}$",  31,
     ["binary substrate",
      "dual pentachoron",
      "deconfined matter sector",
      "Poisson statistics"]),
    (5.0, "#B8E2F2", "#1F6B8C", r"$Z_{62}$",  62,
     ["boundary stratum",
      r"weak-force interface",
      r"contains $36 = n_+(E_6)$",
      r"and $26 = 2(h+1)$ Weinberg"]),
    (8.2, "#F2BBBB", "#8C2626", r"$T_{75}$",  75,
     ["purely ternary",
      "strong-force sector",
      "GUE statistics",
      r"contains $12 = h(E_6)$ order-7"]),
]

box_h = 3.0
box_w = 2.4
box_y = 2.0

for (xc, face, edge, label, count, roles) in strata:
    box = FancyBboxPatch(
        (xc - box_w / 2, box_y),
        box_w, box_h,
        boxstyle="round,pad=0.08,rounding_size=0.18",
        facecolor=face, edgecolor=edge, linewidth=2.5,
    )
    ax.add_patch(box)

    # Stratum name (top)
    ax.text(xc, box_y + box_h - 0.45, label,
            ha="center", va="center", fontsize=22, fontweight="bold",
            color=edge)

    # Element count (centre, large)
    ax.text(xc, box_y + box_h - 1.15, f"{count} elements",
            ha="center", va="center", fontsize=12, fontweight="bold",
            color=edge)

    # Role lines (bottom)
    for i, role in enumerate(roles):
        ax.text(xc, box_y + box_h - 1.7 - 0.32 * i, role,
                ha="center", va="center", fontsize=9, color="#333")

# Sum at the bottom
ax.text(5, 1.4, r"$31 + 62 + 75 = 168 = |\,\mathrm{PSL}(2,7)\,|$",
        ha="center", va="center", fontsize=14, fontweight="bold")

# S₃ arc / arrow showing the universal stabiliser
# Draw three curved arrows above the boxes connecting them cyclically
arrow_y = box_y + box_h + 0.4
for (xa, xb) in [(1.8, 5.0), (5.0, 8.2), (8.2, 1.8)]:
    if xa < xb:
        rad = 0.4
    else:
        rad = -1.5  # the long return arrow arcs higher
    arrow = FancyArrowPatch(
        (xa, arrow_y),
        (xb, arrow_y),
        connectionstyle=f"arc3,rad={rad}",
        arrowstyle="->", mutation_scale=18,
        color="#666", linewidth=1.5, alpha=0.7,
    )
    ax.add_patch(arrow)

# S₃ label above the arrows
ax.text(5, 5.85,
        r"$S_3$  trit automorphism group  "
        r"$=$  universal stabiliser",
        ha="center", va="center", fontsize=12, fontweight="bold",
        color="#444",
        bbox=dict(boxstyle="round,pad=0.4", facecolor="white",
                   edgecolor="#888", linewidth=1.0))

# Side note: matter / weak / strong band
ax.text(5, 0.85,
        r"physical interpretation:  matter $\to$  weak interface  $\to$  strong force",
        ha="center", va="center", fontsize=10, style="italic", color="#555")
ax.text(5, 0.5,
        r"  empirical signature:  Riemann zeros   $\to$  W boson sector   $\to$  glueball / YM gap",
        ha="center", va="center", fontsize=9, style="italic", color="#777")

plt.tight_layout()
plt.savefig(OUT, dpi=200, bbox_inches="tight")
print(f"Saved: {OUT}")
