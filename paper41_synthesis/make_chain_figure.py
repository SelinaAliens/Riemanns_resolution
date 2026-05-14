#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Generate the chain-reducing-RH figure for Paper 40 v2.

A box-and-arrow flow diagram showing the architecture-to-RH chain:
  {binary, threshold, dim 4} → PSL(2,7) on Z[ω]
  → Hardware verification (Papers 24, 25, 26)
  → Discrete architecture (Papers 8, 10, 11)
  → Operator-algebraic theorems (K-modulus + σ-fixed-pivot + overshoot)
  → Empirical confirmation (Paper 39 v3, 5 observables)
  → Structural synthesis — STT theorem (Paper 40 §7.1)
  → Riemann Hypothesis (Paper 40 §7.2)

Style matches existing make_figures.py palette:
  blue  #2c5aa0 / #dde7f5  — substrate / foundational
  red   #c0392b / #fbe5e0  — empirical / hardware
  green #27ae60 / #dff4e3  — synthesis / RH
  gold  #f1c40f / #d4a017  — theorems / pivot
"""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

OUT = os.path.dirname(os.path.abspath(__file__))

# Palette
C_BLUE_E = "#2c5aa0"; C_BLUE_F = "#dde7f5"
C_RED_E = "#c0392b"; C_RED_F = "#fbe5e0"
C_GREEN_E = "#27ae60"; C_GREEN_F = "#dff4e3"
C_GOLD_E = "#d4a017"; C_GOLD_F = "#fff8e1"
C_DARK = "#34495e"
C_BLACK = "#1a1a1a"


def add_box(ax, x, y, w, h, title, body_lines, edge, fill,
            title_color=None, body_color="#2c3e50"):
    """Add a rounded-rectangle box with title (bold) + body lines."""
    box = FancyBboxPatch(
        (x, y), w, h,
        boxstyle="round,pad=0.08",
        linewidth=2,
        edgecolor=edge,
        facecolor=fill,
    )
    ax.add_patch(box)
    if title_color is None:
        title_color = edge
    # Title — top of box
    ax.text(x + w/2, y + h - 0.35, title,
            fontsize=11, weight="bold",
            ha="center", va="top",
            color=title_color)
    # Body lines below title
    n = len(body_lines)
    line_height = 0.32
    body_start_y = y + h - 0.85
    for i, line in enumerate(body_lines):
        ax.text(x + w/2, body_start_y - i*line_height, line,
                fontsize=9, ha="center", va="top",
                color=body_color)


def add_arrow_down(ax, x, y_top, y_bottom, color=C_DARK, lw=2.0):
    """Add a downward arrow."""
    arr = FancyArrowPatch(
        (x, y_top), (x, y_bottom),
        arrowstyle="-|>",
        mutation_scale=22,
        linewidth=lw,
        color=color,
        shrinkA=4, shrinkB=4,
    )
    ax.add_patch(arr)


def fig_chain_to_RH():
    fig, ax = plt.subplots(figsize=(12.5, 14))
    ax.set_xlim(-1.0, 11.0)
    ax.set_ylim(0, 28)
    ax.axis("off")

    # Box geometry: centred on x = 5, width = 7
    bw = 7.0
    bx = 5.0 - bw / 2
    box_specs = [
        # (y_bottom, height, title, body_lines, edge, fill)
        (25.2, 1.8,
         "{binary, threshold, dim 4}",
         ["minimal premises — zero free parameters"],
         C_BLUE_E, C_BLUE_F),
        (22.4, 2.0,
         "FORCING CHAIN  →  PSL(2,7) on Eisenstein lattice ℤ[ω]",
         ["Paper 30 capstone — single algebraic derivation",
          "of the entire discrete substrate"],
         C_BLUE_E, C_BLUE_F),
        (19.4, 2.2,
         "HARDWARE VERIFICATION",
         ["IBM Eagle r3 σ-equivariance",
          "Papers 24, 25, 26  (Stenberg + Hetland)"],
         C_RED_E, C_RED_F),
        (15.8, 2.8,
         "DISCRETE ARCHITECTURE",
         ["168 = 31 + 62 + 75   (Paper 11, S₃-invariant decomp)",
          "ℚ(ζ₂₁) cyclotomic unification   (Paper 8)",
          "9408-vertex bijection   (Paper 8 Computation VB-1)",
          "Four faces of PSL(2,7)   (Paper 10)"],
         C_BLUE_E, C_BLUE_F),
        (12.6, 2.6,
         "OPERATOR-ALGEBRAIC THEOREMS",
         ["K-modulus:  σ-fixed locus = Re(s) = 1/2   (Paper 37 §5)",
          "σ-fixed-pivot:  unique |RRR⟩   (Paper 38 §7.5)",
          "F + P overshoot mechanism   (Paper 19 §4.5)"],
         C_GOLD_E, C_GOLD_F),
        (8.8, 3.2,
         "EMPIRICAL CONFIRMATION",
         ["N_arch(T) = N_RvM(T) at 5 observables   (this paper §8.4)",
          "density < 0.5%       cumulative N(100) = 29 exactly",
          "spacing GUE class    S(T):  r = 0.974,  94.4% variance",
          "specific γₙ:  median < 1% of local spacing   (Appendix B)"],
         C_RED_E, C_RED_F),
        (5.4, 2.8,
         "STRUCTURAL SYNTHESIS — STT THEOREM",
         ["N_arch(T) = N_RvM(T)   exactly   (this paper §7.1)",
          "via Selberg trace formula on X(7) (§5)",
          "+ Plancherel propagator (§6)   +   four tasks (§8.3)"],
         C_GREEN_E, C_GREEN_F),
        (2.6, 2.2,
         "RIEMANN HYPOTHESIS",
         ["All γₙ on  Re(s) = 1/2   (this paper §7.2 corollary)",
          "via  STT  +  K-modulus  +  σ-fixed-pivot"],
         C_GREEN_E, C_GREEN_F),
    ]

    # Draw boxes
    box_tops = []  # store (y_top, y_bottom) for arrow placement
    for y_bot, h, title, body, edge, fill in box_specs:
        add_box(ax, bx, y_bot, bw, h, title, body, edge, fill)
        box_tops.append((y_bot + h, y_bot))

    # Draw arrows between consecutive boxes
    for i in range(len(box_tops) - 1):
        y_top_of_lower = box_tops[i + 1][0]
        y_bottom_of_upper = box_tops[i][1]
        # Arrow goes from upper-box bottom to lower-box top
        add_arrow_down(ax, 5.0, y_bottom_of_upper - 0.05,
                       y_top_of_lower + 0.05,
                       color=C_DARK, lw=2.5)

    # Title
    fig.suptitle(
        "Paper 40 — the chain reducing the Riemann Hypothesis to architecture",
        fontsize=13, weight="bold", y=0.97,
    )

    # ---- Two-axis annotations (v6: convention-aligned orientation) ----
    # Standard Riemann convention: x-axis = Re(s) = σ (horizontal),
    #                              y-axis = Im(s) = T (vertical).
    #
    # LEFT panel (vertical, rotated 90°) carries the y-axis = T-direction content:
    # log-prime drive, cross-stratum tunnel, γₙ as ticks along T at fixed σ = 1/2.
    ax.text(-0.45, 14.0,
            "y-axis  ·  T direction  ·  SCALING / TUNNELING\n"
            "log-prime drive  $D(T) = \\sum_p (1/\\sqrt{p})\\cos(T\\log p)$  ·  "
            "cross-stratum tunnel $B_{31} \\to Z_{62} \\to T_{75}$\n"
            "each γₙ = one tick on the T-axis at fixed σ = 1/2  ·  "
            "Papers 6 [12]  ·  31 [23]  ·  39 [29]",
            fontsize=10, rotation=90, ha="center", va="center",
            weight="bold", color=C_RED_E,
            bbox=dict(boxstyle="round,pad=0.4",
                      facecolor=C_RED_F, edgecolor=C_RED_E, linewidth=1.5))

    # BOTTOM panel (horizontal) carries the x-axis = σ-direction content:
    # first-uplift / axis-genesis at |RRR⟩, K-modulus pinning σ-fixed locus to Re(s) = 1/2.
    ax.text(5.0, 0.8,
            "x-axis  ·  σ direction  ·  FIRST UPLIFT  ·  σ-FIXED LOCUS\n"
            "axis-genesis at $|RRR\\rangle$  ·  "
            "K-modulus pins σ-fixed locus to  $\\mathrm{Re}(s) = 1/2$\n"
            "Paper 38 [27] §7.5  +  Paper 37 [26] §5",
            fontsize=10, ha="center", va="center",
            weight="bold", color=C_GOLD_E,
            bbox=dict(boxstyle="round,pad=0.45",
                      facecolor=C_GOLD_F, edgecolor=C_GOLD_E, linewidth=1.5))

    plt.tight_layout(rect=[0, 0, 1, 0.96])
    out = os.path.join(OUT, "fig40_chain_to_RH.png")
    plt.savefig(out, dpi=180, bbox_inches="tight", facecolor="white")
    plt.close()
    print(f"Generated: {out}")


if __name__ == "__main__":
    fig_chain_to_RH()
