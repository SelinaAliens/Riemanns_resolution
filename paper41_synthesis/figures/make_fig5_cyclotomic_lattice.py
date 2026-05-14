#!/usr/bin/env python3
"""
make_fig5_cyclotomic_lattice.py

Paper 41 Figure 5: The cyclotomic unification ℚ(ζ₂₁) (Paper 8 [14] §5).

Hasse diagram of the relevant subfield lattice:

                    ℚ(ζ₂₁)    [deg 12 = h(E₆)]
                   /        \
              ℚ(ζ₇)            ℚ(ζ₃) = ℚ(ω)
             /  [deg 6]           [deg 2,
        ℚ(ζ₇)⁺   [deg 3]            Eisenstein CM]
             \                   /
              \                 /
                       ℚ        (rationals)

The figure shows the chain ℚ ⊂ ℚ(ζ₃) and ℚ ⊂ ℚ(ζ₇)⁺ ⊂ ℚ(ζ₇), with their
compositum ℚ(ζ₂₁) of degree 12 = h(E₆), making explicit that the cyclic
Galois group Gal(ℚ(ζ₇)⁺/ℚ) ≅ ℤ/3 referenced in §5.3, §8.3.2, and Appendix C
lives at the cubic real subfield of the Klein-quartic CM field.
"""
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

HERE = Path(__file__).resolve().parent
OUT = HERE / "fig5_cyclotomic_lattice.png"


# =================================================================
# Layout
# =================================================================

fig, ax = plt.subplots(figsize=(9.5, 8.5))
ax.set_xlim(0, 10)
ax.set_ylim(0, 10)
ax.set_aspect("equal")
ax.axis("off")

# Title
ax.text(5, 9.55,
        r"Cyclotomic unification:  $\mathbb{Q}(\zeta_{21})$  contains both arithmetic ambients",
        ha="center", va="center", fontsize=14, fontweight="bold")
ax.text(5, 9.10,
        r"Galois degree $\varphi(21) = 12 = h(E_6)$  $=$  Coxeter number of $E_6$"
        r"  (Paper 8 §5 Theorem)",
        ha="center", va="center", fontsize=10, style="italic", color="#444")

# Nodes: (label, x, y, color_face, color_edge, role)
nodes = {
    "Q21":     (r"$\mathbb{Q}(\zeta_{21})$",   5.0, 7.6, "#E8D4F2", "#5B2C7F",
                r"compositum, degree $12 = h(E_6)$"),
    "Q7":      (r"$\mathbb{Q}(\zeta_7)$",        2.5, 5.6, "#D4E8F2", "#1F6B8C",
                r"Klein-quartic CM field, degree 6"),
    "Q7plus":  (r"$\mathbb{Q}(\zeta_7)^+$",      2.5, 3.4, "#B8E2F2", "#1F6B8C",
                r"real cubic subfield, $\mathrm{Gal} \cong \mathbb{Z}/3$"),
    "Q3":      (r"$\mathbb{Q}(\zeta_3) = \mathbb{Q}(\omega)$", 7.6, 5.6,
                "#FFF4B0", "#B8860B",
                r"Eisenstein CM field, degree 2"),
    "Q":       (r"$\mathbb{Q}$",                 5.0, 1.3, "#EEEEEE", "#444444",
                r"base field"),
}


def draw_node(label, x, y, face, edge, w=2.2, h=0.7):
    box = FancyBboxPatch(
        (x - w / 2, y - h / 2),
        w, h,
        boxstyle="round,pad=0.08,rounding_size=0.16",
        facecolor=face, edgecolor=edge, linewidth=2.2,
    )
    ax.add_patch(box)
    ax.text(x, y, label, ha="center", va="center",
            fontsize=14, fontweight="bold", color=edge)


# Draw nodes
for key, (label, x, y, face, edge, role) in nodes.items():
    draw_node(label, x, y, face, edge)


# Inclusion lines with degree labels
def draw_edge(a, b, deg_label, deg_offset=(0, 0), color="#666"):
    x1, y1 = nodes[a][1], nodes[a][2]
    x2, y2 = nodes[b][1], nodes[b][2]
    # offset endpoints slightly so they don't overlap node borders
    dy = 0.42
    if y1 > y2:
        y1 -= dy; y2 += dy
    else:
        y1 += dy; y2 -= dy
    ax.plot([x1, x2], [y1, y2], color=color, linewidth=1.8, zorder=1)
    # Degree label at midpoint
    mx, my = (x1 + x2) / 2, (y1 + y2) / 2
    ax.text(mx + deg_offset[0], my + deg_offset[1], deg_label,
            ha="center", va="center", fontsize=11, color=color,
            bbox=dict(boxstyle="round,pad=0.2", facecolor="white",
                       edgecolor=color, linewidth=0.8))


# Edges: from lower to upper
draw_edge("Q", "Q3",    r"$[\,2\,]$",        deg_offset=(0.35, 0))
draw_edge("Q", "Q7plus", r"$[\,3\,]$",        deg_offset=(-0.35, 0))
draw_edge("Q7plus", "Q7", r"$[\,2\,]$",       deg_offset=(-0.35, 0))
draw_edge("Q7", "Q21", r"$[\,2\,]$",          deg_offset=(-0.40, 0))
draw_edge("Q3", "Q21", r"$[\,6\,]$",          deg_offset=(0.40, 0))


# Role descriptions (small captions next to each node)
roles = {
    "Q21":    ("right",  r"degree $12$ over $\mathbb{Q}$"
                          "\n"
                          r"period of $E_6$ ouroboros"),
    "Q7":     ("left",   r"Klein-quartic CM field"
                          "\n"
                          r"$\mathrm{Gal}(\mathbb{Q}(\zeta_7)/\mathbb{Q}) \cong \mathbb{Z}/6$"),
    "Q7plus": ("left",   r"real cubic subfield (Paper 8 §6.2)"
                          "\n"
                          r"$\mathrm{Gal} \cong \mathbb{Z}/3 \subset S_3$ (univ. stab.)"),
    "Q3":     ("right",  r"Eisenstein lattice $\mathbb{Z}[\omega]$"
                          "\n"
                          r"merkabit arithmetic ambient"),
    "Q":      ("center", ""),
}

for key, (side, text) in roles.items():
    if not text:
        continue
    label, x, y, face, edge, role = nodes[key]
    if side == "right":
        rx, ry, ha = x + 1.6, y, "left"
    elif side == "left":
        rx, ry, ha = x - 1.6, y, "right"
    else:
        rx, ry, ha = x, y - 0.65, "center"
    ax.text(rx, ry, text, ha=ha, va="center", fontsize=8.5,
            color="#444", style="italic")

# Annotation block below
ax.text(5, 0.55,
        r"Linearly disjoint:  $\gcd(3, 7) = 1$  $\Rightarrow$  "
        r"$\mathbb{Q}(\zeta_{21}) = \mathbb{Q}(\zeta_3) \cdot \mathbb{Q}(\zeta_7)$ "
        r"with $\mathrm{Gal}(\mathbb{Q}(\zeta_{21})/\mathbb{Q}) \cong \mathbb{Z}/2 \times \mathbb{Z}/6$",
        ha="center", va="center", fontsize=9.5, style="italic", color="#333")

plt.tight_layout()
plt.savefig(OUT, dpi=200, bbox_inches="tight")
print(f"Saved: {OUT}")
