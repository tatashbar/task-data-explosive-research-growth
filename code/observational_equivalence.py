"""Example of Section 6: identical observations on a bounded domain.

Domain O: 1 <= A <= 2, 1/2 <= S <= 1, 0 < k/S <= 10.
1. Certified bound (Proposition 1(a)): every clearing price on O is at least
   u_min = max over d0 of min{ q(d0 / A_min), (F(d0) / r_max)^(1/(1-a)) },
   so the largest machine-assigned relative difficulty is at most q^{-1}(u_min).
   The bound is evaluated in 50-digit arithmetic (mpmath).
2. The splice point v0 = 400 lies above that bound.  Two profiles that equal
   the head (1+v)^(-1) on [0, v0] and have tails of exponent 1/2 ("fast") and
   2 ("slow") are compared with the head on a grid of O: frontier, price and
   labeled allocations.
3. Outside O (large compute per scientist) the three profiles differ.
Output: results/observational_equivalence.out
"""
import math, os, sys
import mpmath as mp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tasks import Profile, frontier, labeled_allocation, A_EXP, P_TAIL

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results",
                   "observational_equivalence.out")
lines = []
def say(s=""):
    print(s); lines.append(s)

A_MIN, R_MAX, V0 = 1, 10, 400

# 1. certified lower bound on clearing prices over O
mp.mp.dps = 50
a, p = mp.mpf(1) / 2, mp.mpf(2) / 13
def bound(d0):
    q = 1 / (1 + d0 / A_MIN)
    F = 1 - (1 + d0) ** (-p)
    return min(q, (F / R_MAX) ** (1 / (1 - a)))
best_d0, best = None, mp.mpf(0)
for d0 in range(1, 2001):
    b = bound(mp.mpf(d0))
    if b > best:
        best, best_d0 = b, d0
vbound = 1 / best - 1
say("Certified bound (Proposition 1(a)) on the domain O: A >= 1, k/S <= 10")
say(f"  best d0 = {best_d0},  u_min = {mp.nstr(best, 12)},  q^-1(u_min) = {mp.nstr(vbound, 12)}")
say(f"  splice point v0 = {V0} exceeds the bound: {vbound < V0}")
say()

head = Profile()
fast = Profile(v0=V0, beta=0.5)
slow = Profile(v0=V0, beta=2.0)

# 2. comparison on a grid of O
say("Grid of O: A in {1, 1.25, 1.5, 1.75, 2}, S in {0.5, 0.75, 1}, k/S in {0.01, 0.1, 1, 3, 10}")
maxrelR = maxrelu = maxalloc = 0.0
maxv = 0.0
count = 0
for A in [1.0, 1.25, 1.5, 1.75, 2.0]:
    for S in [0.5, 0.75, 1.0]:
        for r in [0.01, 0.1, 1.0, 3.0, 10.0]:
            k = r * S
            Rh, uh, vh = frontier(head, A, k, S)
            maxv = max(maxv, vh)
            for prof in (fast, slow):
                R, u, v = frontier(prof, A, k, S)
                maxrelR = max(maxrelR, abs(R - Rh) / Rh)
                maxrelu = max(maxrelu, abs(u - uh) / uh)
                for d in [0.01, 0.5, 2.0, 10.0, 100.0, 1e3, 1e5]:
                    m1, s1 = labeled_allocation(prof, A, k, S, d)
                    m0, s0 = labeled_allocation(head, A, k, S, d)
                    maxalloc = max(maxalloc, abs(m1 - m0) / max(m0, 1e-300) if m0 > 0 else abs(m1),
                                   abs(s1 - s0) / max(s0, 1e-300) if s0 > 0 else abs(s1))
            count += 1
say(f"  points: {count}; largest machine-assigned relative difficulty on the grid: {maxv:.4f}")
say(f"  max relative difference, frontier R (fast and slow vs head): {maxrelR:.2e}")
say(f"  max relative difference, clearing price u:                  {maxrelu:.2e}")
say(f"  max relative difference, labeled inputs at 7 labels:        {maxalloc:.2e}")
say()

# 3. outside O
say("Outside O (A = 1, S = 1): frontier R and machine-assigned relative difficulty v*")
say(f"  {'k/S':>8} {'R head':>14} {'R fast':>14} {'R slow':>14} {'v* head':>12} {'v* fast':>12} {'v* slow':>12}")
for r in [10.0, 1e2, 1e3, 1e4, 1e5, 1e6]:
    vals = [frontier(pr, 1.0, r, 1.0) for pr in (head, fast, slow)]
    say(f"  {r:8.0e} {vals[0][0]:14.6f} {vals[1][0]:14.6f} {vals[2][0]:14.6f} "
        f"{vals[0][2]:12.4g} {vals[1][2]:12.4g} {vals[2][2]:12.4g}")

os.makedirs(os.path.dirname(OUT), exist_ok=True)
with open(OUT, "w", encoding="utf-8", newline="\n") as fh:
    fh.write("\n".join(lines) + "\n")
