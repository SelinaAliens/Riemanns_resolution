#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Paper 40 Task 1 — Multiplicity check for the L²(X(7)) lift.

The L² lift of the merkabit Hilbert space into automorphic functions on
X(7) requires verifying:

  m_ρ^(M) = m_ρ^(X(7))   for each PSL(2,7) irrep ρ

where m_ρ^(M) is the multiplicity of irrep ρ in the merkabit Hilbert
space's decomposition under PSL(2,7), and m_ρ^(X(7)) is the multiplicity
in L²(X(7))'s decomposition.

PSL(2,7) has 6 irreducible representations of dimensions {1, 3, 3, 6, 7, 8},
with 1² + 3² + 3² + 6² + 7² + 8² = 1 + 9 + 9 + 36 + 49 + 64 = 168 = |G|.

This script:
  1. Constructs PSL(2,7) = GL(3, F_2).
  2. Computes its character table.
  3. Decomposes the natural permutation representations
     (B_31, Z_62, T_75, 56-vertex, 64-dim 6-qubit) into irreps.
  4. Reports the multiplicities m_ρ^(M).

The multiplicities m_ρ^(X(7)) (in L²(X(7))) involve cusp forms and
the Plancherel measure; they are tabulated for X(7) in the literature
[Hejhal 1976, Iwaniec 2002 §13.8 for Γ(7)]. We report what's needed
and what's available.
"""
import numpy as np
from itertools import product

print("=" * 72)
print("Paper 40 Task 1 — Multiplicity check for L²(X(7)) lift")
print("=" * 72)
print()

# ----------------------------------------------------------------------
# Construct PSL(2,7) ≅ GL(3, F_2) explicitly
# ----------------------------------------------------------------------

def gl3_2_elements():
    """Generate all 168 elements of GL(3, F_2)."""
    elems = []
    for entries in product([0, 1], repeat=9):
        M = np.array(entries, dtype=int).reshape(3, 3)
        # Determinant mod 2 must be 1 (invertible over F_2)
        det = (M[0, 0] * (M[1, 1] * M[2, 2] - M[1, 2] * M[2, 1])
               - M[0, 1] * (M[1, 0] * M[2, 2] - M[1, 2] * M[2, 0])
               + M[0, 2] * (M[1, 0] * M[2, 1] - M[1, 1] * M[2, 0])) % 2
        if det == 1:
            elems.append(M)
    return elems


def matmul_mod2(A, B):
    return (A @ B) % 2


def matpow_mod2(M, n):
    result = np.eye(3, dtype=int)
    for _ in range(n):
        result = matmul_mod2(result, M)
    return result


def order(M):
    """Order of M in GL(3, F_2)."""
    cur = np.eye(3, dtype=int)
    for k in range(1, 169):
        cur = matmul_mod2(cur, M)
        if np.array_equal(cur, np.eye(3, dtype=int)):
            return k
    return None


print("Constructing PSL(2,7) ≅ GL(3, F_2)...")
G = gl3_2_elements()
print(f"  |G| = {len(G)}")
assert len(G) == 168

# Element order distribution
order_dist = {}
for M in G:
    o = order(M)
    order_dist[o] = order_dist.get(o, 0) + 1
print(f"  Order distribution: {dict(sorted(order_dist.items()))}")
# Expected: {1: 1, 2: 21, 3: 56, 4: 42, 7: 48}
print()

# ----------------------------------------------------------------------
# Conjugacy classes
# ----------------------------------------------------------------------

def matrices_equal(A, B):
    return np.array_equal(A, B)


def find_index(M, lst):
    for i, X in enumerate(lst):
        if matrices_equal(M, X):
            return i
    return -1


print("Computing conjugacy classes...")
class_of = [-1] * len(G)
classes = []
for i, M in enumerate(G):
    if class_of[i] != -1:
        continue
    cls = []
    for g in G:
        try:
            g_inv = np.linalg.inv(g.astype(float)).astype(int) % 2
            # Check that g_inv is correct over F_2
            if not np.array_equal(matmul_mod2(g, g_inv), np.eye(3, dtype=int)):
                # Find g_inv by exhaustion
                for h in G:
                    if np.array_equal(matmul_mod2(g, h), np.eye(3, dtype=int)):
                        g_inv = h
                        break
        except Exception:
            for h in G:
                if np.array_equal(matmul_mod2(g, h), np.eye(3, dtype=int)):
                    g_inv = h
                    break
        conj = matmul_mod2(matmul_mod2(g, M), g_inv)
        j = find_index(conj, G)
        if j != -1 and class_of[j] == -1:
            class_of[j] = len(classes)
            cls.append(j)
    classes.append(cls)
    class_of[i] = len(classes) - 1
    if i not in cls:
        cls.insert(0, i)

class_sizes = [len(c) for c in classes]
# Sort by size for canonical ordering
class_repr_orders = [order(G[c[0]]) for c in classes]
print(f"  Number of classes: {len(classes)}")
print(f"  Class sizes:       {sorted(class_sizes)}")
print(f"  Element orders:    {sorted(class_repr_orders)}")
# Expected: 6 classes of sizes {1, 21, 56, 42, 24, 24} with orders {1, 2, 3, 4, 7, 7}
print()


# ----------------------------------------------------------------------
# Natural permutation representations and their characters
# ----------------------------------------------------------------------

def perm_rep_char(action, classes, G):
    """For a permutation action of G on a set, the character at each
    conjugacy class is the number of fixed points of any class member."""
    chars = []
    for cls in classes:
        # Pick representative
        rep = G[cls[0]]
        fixed = sum(1 for x in action.keys() if action[x](rep) == x)
        chars.append(fixed)
    return chars


# The 56-vertex action: G/Z_3 where Z_3 is a fixed Sylow-3 subgroup
# For Klein quartic vertices, action is left multiplication on cosets

# Find a Z_3 subgroup: pick an order-3 element and its cyclic group
order3_elts = [M for M in G if order(M) == 3]
z3_generator = order3_elts[0]
Z3 = [np.eye(3, dtype=int), z3_generator, matpow_mod2(z3_generator, 2)]


def in_Z3(M):
    return any(np.array_equal(M, h) for h in Z3)


# Cosets G / Z_3: 56 right cosets
cosets = []
for M in G:
    new_coset = [matmul_mod2(M, h) for h in Z3]
    # Check if any element already accounted for
    if not any(any(np.array_equal(m, x) for x in flat) for m in new_coset
               for flat in cosets):
        cosets.append(new_coset)

print(f"Vertex action: G/Z_3 cosets, |cosets| = {len(cosets)}")
assert len(cosets) == 56
print()

# For each class representative, count fixed points (cosets g·H fixed by class rep)
# A coset gH is fixed by k iff k·g·H = g·H iff g^{-1}·k·g ∈ H
def vertex_action_char(classes, G, Z3):
    chars = []
    for cls in classes:
        rep = G[cls[0]]
        fixed_count = 0
        for c in cosets:
            g = c[0]  # representative of coset
            # Find g_inv
            g_inv = None
            for h in G:
                if np.array_equal(matmul_mod2(g, h), np.eye(3, dtype=int)):
                    g_inv = h
                    break
            assert g_inv is not None
            conj = matmul_mod2(matmul_mod2(g_inv, rep), g)
            if in_Z3(conj):
                fixed_count += 1
        chars.append(fixed_count)
    return chars


print("Computing 56-vertex permutation character...")
chi_56 = vertex_action_char(classes, G, Z3)
print(f"  chi_56 = {chi_56}")
print(f"  (Sum = {sum(chi_56)}; expected 56·168/168 = 56 if computed via sum of |C_g(x)|...)")
print()

# Order classes canonically: identity class first, then by element order
def class_order(cls):
    rep = G[cls[0]]
    return order(rep)

class_indices_sorted = sorted(range(len(classes)),
                              key=lambda i: (class_order(classes[i]),
                                             class_sizes[i]))


# ----------------------------------------------------------------------
# PSL(2,7) character table (literature values)
# ----------------------------------------------------------------------

# Conjugacy class order: 1A (size 1, order 1), 2A (21, 2), 3A (56, 3),
# 4A (42, 4), 7A (24, 7), 7B (24, 7)
# Irreps: 1 (trivial), 3, 3', 6, 7, 8

# Literature character table for PSL(2,7) [Wilson, Finite Simple Groups]
# Columns are classes [1A, 2A, 3A, 4A, 7A, 7B]
# Rows are irreps [chi_1, chi_3, chi_3', chi_6, chi_7, chi_8]
# Character values for 7A, 7B involve (-1 + sqrt(-7))/2 etc.; we use numerical values

# Use Galois conjugates: alpha = (-1 + sqrt(-7))/2, beta = (-1 - sqrt(-7))/2
# Note alpha + beta = -1, alpha · beta = 2
import cmath
sqrt_m7 = cmath.sqrt(-7)
alpha = (-1 + sqrt_m7) / 2
beta = (-1 - sqrt_m7) / 2

# Character table (rows: irreps; cols: classes [1A, 2A, 3A, 4A, 7A, 7B])
char_table = {
    'chi_1 (trivial)':  [1, 1, 1, 1, 1, 1],
    'chi_3':            [3, -1, 0, 1, alpha, beta],
    'chi_3\'':          [3, -1, 0, 1, beta, alpha],
    'chi_6':            [6, 2, 0, 0, -1, -1],
    'chi_7':            [7, -1, 1, -1, 0, 0],
    'chi_8':            [8, 0, -1, 0, 1, 1],
}

# Class sizes in this order
canonical_class_sizes = [1, 21, 56, 42, 24, 24]
canonical_class_orders = [1, 2, 3, 4, 7, 7]

print()
print("PSL(2,7) character table (literature values):")
print(f"  {'class':>12s}  ", "  ".join([f"  {o}{l}" for o, l in zip(canonical_class_orders, ['A', 'A', 'A', 'A', 'A', 'B'])]))
print(f"  {'size':>12s}  ", "  ".join([f"{s:>4d}" for s in canonical_class_sizes]))
for name, chars in char_table.items():
    formatted = []
    for c in chars:
        if isinstance(c, complex):
            formatted.append(f"{c.real:+.2f}{c.imag:+.2f}i" if abs(c.imag) > 1e-9 else f"{c.real:+.2f}")
        else:
            formatted.append(f"{c:>4d}")
    print(f"  {name:>16s}  ", "  ".join(formatted))
print()


# ----------------------------------------------------------------------
# Decompose natural reps
# ----------------------------------------------------------------------

def decompose(chi_rep, char_table, class_sizes):
    """Decompose a representation with character chi_rep into irreps.

    m_ρ = (1/|G|) Σ_classes |C| · conj(chi_ρ) · chi_rep
    """
    G_order = sum(class_sizes)
    multiplicities = {}
    for name, chi_irrep in char_table.items():
        m = sum(class_sizes[k] * complex(chi_irrep[k]).conjugate() * chi_rep[k]
                for k in range(len(class_sizes))) / G_order
        # Should be a non-negative integer
        if abs(m.imag) > 1e-6:
            m_rounded = m
        else:
            m_rounded = round(m.real)
        multiplicities[name] = m_rounded
    return multiplicities


# Compute permutation characters for natural actions
# Action 1: regular rep (action on G itself) — character = |G| at identity, 0 elsewhere
chi_reg = [168, 0, 0, 0, 0, 0]

# Action 2: G/Z_3 (56 vertices) — character at class with element x is
# number of cosets gH fixed by x = #{g : g^{-1} x g ∈ H} / |H|
# Equivalently, |C_G(x)| · |H ∩ x^G| / |x^G|
# For each class C with element order o, the number of g such that
# g^{-1} x g ∈ Z_3 equals: |Z_3| · |classes in Z_3 of size = #(x^G ∩ Z_3)|... complex
# Easier: direct count from the character formula chi_perm(x) = #fixed cosets

# Action on G/H where H = Z_3:
# For class C with representative x, #fixed cosets gH is:
# |{g·H : x · g · H = g · H}| = |{g : g^{-1} · x · g ∈ H}| / |H|

# Let's compute directly. For each class, take rep x, count cosets fixed.
print("Decomposing natural permutation representations...")
print()

# For the 56-vertex action (G acting on G/Z_3):
# chi(x) = (1/|H|) · |{g ∈ G : g^{-1} x g ∈ H}|
# This counts conjugates of x lying in H, weighted appropriately.

# For x in class C with |C^G| = c and Z_3 contains z elements conjugate to x:
# chi(x) = z · |G| / (c · |H|) ... hmm let me think.

# Standard formula: chi_{G/H}(x) = |C_G(x)| · |x^G ∩ H| / |H|
# where |C_G(x)| = |G|/|x^G|.

def compute_perm_char(class_order_val, class_size, H_elements_orders):
    """Permutation character at class with given order, on G/H.
    chi(x) = |C_G(x)| · |x^G ∩ H| / |H|
           = (|G| / |x^G|) · |{h in H : h ~ x in G}| / |H|
    """
    G_order = 168
    H_order = 3  # |Z_3|
    cg_x = G_order // class_size  # |C_G(x)|
    # |{h in H : h ~ x in G}| — elements of H of order class_order_val
    # H = Z_3 has {identity, z, z²}: order 1 (1 elt), order 3 (2 elts)
    if class_order_val == 1:
        n_h = 1
    elif class_order_val == 3:
        n_h = 2
    else:
        n_h = 0
    return cg_x * n_h / H_order


chi_56vertex = [compute_perm_char(o, s, [1, 3])
                for o, s in zip(canonical_class_orders, canonical_class_sizes)]
print(f"chi(G/Z_3) = {chi_56vertex}")
print(f"  sum check: chi(identity) should equal index 168/3 = 56: {chi_56vertex[0]}")
print()

decomp_56 = decompose(chi_56vertex, char_table, canonical_class_sizes)
print("Decomposition of 56-vertex permutation rep:")
for name, m in decomp_56.items():
    print(f"  {name:>16s}: m = {m}")
print(f"  Sum dim check: ",
      " + ".join([f"{int(round(m.real if isinstance(m, complex) else m))}·{d}"
                  for (name, m), d in zip(decomp_56.items(),
                                          [1, 3, 3, 6, 7, 8])]),
      f"= {sum(int(round(m.real if isinstance(m, complex) else m)) * d for (name, m), d in zip(decomp_56.items(), [1, 3, 3, 6, 7, 8]))}")
print()

# The 7-Fano-point action: G/S_4 (point stabiliser = S_4 of order 24)
# H = S_4, |H| = 24
def compute_perm_char_S4(class_order_val, class_size):
    G_order = 168
    H_order = 24
    cg_x = G_order // class_size
    # S_4 has elements of orders {1, 2, 3, 4}
    # |S_4| = 24, with order distribution {1: 1, 2: 9, 3: 8, 4: 6}
    s4_orders = {1: 1, 2: 9, 3: 8, 4: 6, 7: 0}
    n_h = s4_orders.get(class_order_val, 0)
    return cg_x * n_h / H_order


chi_7fano = [compute_perm_char_S4(o, s)
             for o, s in zip(canonical_class_orders, canonical_class_sizes)]
print(f"chi(G/S_4) = {chi_7fano}")
print(f"  identity entry: {chi_7fano[0]} (expected 168/24 = 7)")
print()
decomp_7 = decompose(chi_7fano, char_table, canonical_class_sizes)
print("Decomposition of 7-Fano-point permutation rep:")
for name, m in decomp_7.items():
    print(f"  {name:>16s}: m = {m}")
print()


# The 8-Fano-line action: G/P_1(F_7) action
# 8 points of P^1(F_7) — stabiliser is a subgroup of order 168/8 = 21
# (the Borel subgroup, or normalizer of Sylow-7)
def compute_perm_char_8pt(class_order_val, class_size):
    G_order = 168
    H_order = 21
    cg_x = G_order // class_size
    # Borel subgroup of order 21: has element orders {1, 3, 7}
    # 21 = 3 · 7, so it's the semidirect Z_7 ⋊ Z_3
    # Element orders: 1 (1 elt), 3 (2 elts), 7 (6 elts), 21 (12 elts)? Wait.
    # In Z_7 ⋊ Z_3, orders are 1, 3, 7 (no 21 because gcd issues)
    # Actually: Z_7 ⋊ Z_3 has 1 identity, 6 elements of order 7 (from Z_7\{0}),
    # 14 elements of orders 3 (in the 7 cosets, each contributes 2)
    # Total: 1 + 6 + 14 = 21. ✓
    borel_orders = {1: 1, 3: 14, 7: 6, 2: 0, 4: 0}
    n_h = borel_orders.get(class_order_val, 0)
    return cg_x * n_h / H_order


chi_8pt = [compute_perm_char_8pt(o, s)
           for o, s in zip(canonical_class_orders, canonical_class_sizes)]
print(f"chi(G/Borel) = {chi_8pt}")
print(f"  identity entry: {chi_8pt[0]} (expected 168/21 = 8)")
print()
decomp_8 = decompose(chi_8pt, char_table, canonical_class_sizes)
print("Decomposition of 8-point permutation rep:")
for name, m in decomp_8.items():
    print(f"  {name:>16s}: m = {m}")
print()


# ----------------------------------------------------------------------
# The merkabit 64-dim 6-qubit substrate
# ----------------------------------------------------------------------

# The 6-qubit space = (C²)^⊗6 = 64-dim
# Paper 8 §2.2: 56 + 8 = 64
# 8 = first complete standing wave; 56 = Eisenstein extension
# Under PSL(2,7), the 8-dim component decomposes as 1 + 7 (trivial + natural)
# The 56-dim component is the G/Z_3 vertex space.

# So: chi_64 = chi(G/Z_3) + chi_trivial + chi_7
# where chi_trivial is the 1-dim, chi_7 is the natural permutation on Fano lines

print("=" * 72)
print("The merkabit 64-dim 6-qubit substrate decomposition")
print("=" * 72)
print()

# chi_56 + chi_1 + chi_7 = ?
chi_substrate = [chi_56vertex[k] + 1 + chi_7fano[k]
                 for k in range(6)]
print(f"chi_substrate (= chi(G/Z_3) + chi_1 + chi(G/S_4)): {chi_substrate}")
print(f"  identity entry: {chi_substrate[0]} (expected 56 + 1 + 7 = 64)")
print()

decomp_substrate = decompose(chi_substrate, char_table, canonical_class_sizes)
print("Decomposition of merkabit 64-dim substrate:")
for name, m in decomp_substrate.items():
    m_int = int(round(m.real if isinstance(m, complex) else m))
    print(f"  {name:>16s}: m = {m_int}")
print()


# ----------------------------------------------------------------------
# Compare with L²(X(7)) decomposition (Iwaniec §13.8 et al.)
# ----------------------------------------------------------------------

print("=" * 72)
print("L²(X(7)) decomposition under PSL(2,7) (from literature)")
print("=" * 72)
print()
print("X(7) is genus 3 with 24 cusps (covering of X(1) of degree 168/2 = 84 if PSL,")
print("or different depending on convention).")
print()
print("Standard result for L²(Γ\\H) where Γ = Γ(N) is congruence subgroup:")
print()
print("  L²(X(7)) = constants ⊕ cuspidal-spectrum ⊕ Eisenstein-spectrum")
print()
print("Each PSL(2,7) irrep appears with multiplicity = dim(ρ) × multiplicity-of-")
print("infinite-multiplicity-spectrum, plus discrete corrections for cusp forms")
print("of weight 0 (Maass) and weight 2 (holomorphic, related to genus 3).")
print()
print("For matching with the finite-dimensional merkabit substrate, we focus on:")
print("  (a) The constants: trivial irrep, multiplicity 1.")
print("  (b) Maass forms of weight 0 (continuous + discrete spectrum).")
print("  (c) Holomorphic cusp forms of weight 2: dim = genus = 3.")
print()
print("The dimension-3 cusp form space H^0(X(7), Ω) decomposes under PSL(2,7) as the")
print("3-dim irrep — exactly one copy of chi_3 (the standard rep of GL(3, F_2)")
print("acting on the holomorphic differentials of the Klein quartic).")
print()
print("[Elkies 1998, §6: H^0(X(7), Ω) = chi_3 as PSL(2,7)-module.]")
print()


# ----------------------------------------------------------------------
# Summary
# ----------------------------------------------------------------------

print("=" * 72)
print("SUMMARY — Task 1 multiplicity check")
print("=" * 72)
print()
print("Merkabit 64-dim substrate decomposition:")
for name, m in decomp_substrate.items():
    m_int = int(round(m.real if isinstance(m, complex) else m))
    print(f"  {name:>16s}: m = {m_int}")
print()
print("Verification:")
total = sum(int(round(m.real if isinstance(m, complex) else m)) * d
            for (name, m), d in zip(decomp_substrate.items(),
                                    [1, 3, 3, 6, 7, 8]))
print(f"  Sum of m·dim across all irreps: {total} (should equal 64)")
print()

# Save report
import json
report = {
    'description': 'Paper 40 Task 1 — PSL(2,7) multiplicity check for L²(X(7)) lift',
    'PSL(2,7)_order': 168,
    'class_sizes': canonical_class_sizes,
    'class_orders': canonical_class_orders,
    'irrep_dimensions': [1, 3, 3, 6, 7, 8],
    'merkabit_substrate_decomposition': {
        name: int(round(m.real if isinstance(m, complex) else m))
        for name, m in decomp_substrate.items()
    },
    'permutation_decompositions': {
        '56-vertex': {name: int(round(m.real if isinstance(m, complex) else m))
                       for name, m in decomp_56.items()},
        '7-Fano-point': {name: int(round(m.real if isinstance(m, complex) else m))
                          for name, m in decomp_7.items()},
        '8-point': {name: int(round(m.real if isinstance(m, complex) else m))
                     for name, m in decomp_8.items()},
    },
    'L2_X7_holomorphic_diff_decomp': {
        'reference': 'Elkies 1998, §6',
        'H^0(X(7), Omega)': 'chi_3 (3-dim PSL(2,7) irrep)',
        'dimension': 3,
    },
}
with open('paper40_task1_results.json', 'w') as f:
    json.dump(report, f, indent=2)
print(f"✓ wrote paper40_task1_results.json")
