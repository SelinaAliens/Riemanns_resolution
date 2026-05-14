#!/usr/bin/env python3
"""
make_zeros_cache.py

Regenerate first_2000_zeros.npz using mpmath.zetazero at 20-digit precision.

Runtime: roughly 5-15 minutes on a standard laptop, depending on CPU.
Output: first_2000_zeros.npz with key "gamma" — a 1-D float64 array of the
first 2000 non-trivial Riemann zero heights γ_n.

The cache file is bundled in this directory; rerun this script only if you
want to regenerate from scratch or extend the count.
"""
from pathlib import Path
import numpy as np
import mpmath
import time

mpmath.mp.dps = 20
OUT = Path(__file__).resolve().parent / "first_2000_zeros.npz"
N = 2000

print(f"Generating first {N} Riemann zeros at {mpmath.mp.dps} decimal places")
print(f"Output: {OUT}")
print()

t0 = time.time()
gammas = np.empty(N, dtype=float)
for n in range(1, N + 1):
    gammas[n - 1] = float(mpmath.zetazero(n).imag)
    if n % 100 == 0:
        print(f"  n={n:>4d}  γ_n = {gammas[n-1]:.6f}  "
              f"elapsed = {time.time()-t0:.0f}s")

np.savez(OUT, gamma=gammas)
print()
print(f"Wrote {N} zeros to {OUT} in {time.time()-t0:.0f}s")
print(f"γ range: [{gammas[0]:.4f}, {gammas[-1]:.4f}]")
