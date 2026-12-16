"""Checks of Lemma 1 and Lemma 2 of the paper at random points.

Lemma 1: the optimal allocation implied by the clearing price u* uses exactly the
budgets k and S, and its CES output equals the dual value R; the dual value is
not above a direct grid minimisation of (S + u k) / J(u)^(1/a).
Lemma 2: k_R / M^(1/a) <= R <= 2 k_R / M^(1/a), M = E min(Q^(-a), (k/S)^a).
Profiles: head (1+v)^(-1), and the 'fast' and 'slow' splices of Section 6.
Output: results/frontier_checks.out
"""
import math, os, random, sys
from scipy.integrate import quad
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tasks import Profile, frontier, frontier_by_grid, moments, A_EXP, P_TAIL

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "frontier_checks.out")
lines = []
def say(s=""):
    print(s); lines.append(s)

a, p = A_EXP, P_TAIL
sig = 1.0 - a
profiles = {"head": Profile(), "fast": Profile(v0=400.0, beta=0.5), "slow": Profile(v0=400.0, beta=2.0)}

def integrate_t(fun, t0, t1):
    tot, n = 0.0, max(1, int((t1 - t0) / 10.0) + 1)
    for i in range(n):
        x0 = t0 + (t1 - t0) * i / n; x1 = t0 + (t1 - t0) * (i + 1) / n
        tot += quad(fun, x0, x1, epsabs=0.0, epsrel=1e-11, limit=400)[0]
    return tot

def allocation_check(prof, A, k, S):
    R, u, vstar = frontier(prof, A, k, S)
    E1, ph, J = moments(prof, A, u)
    zeta = S / ph
    tc = math.log1p(A * vstar)
    dens = lambda t: p * math.exp(-p * t)
    Qf = lambda t: prof.q(math.expm1(t) / A)
    # machine tasks t < tc: machine input m = zeta u^-sig Q^-a, services x = Q m
    mach = integrate_t(lambda t: zeta * u ** (-sig) * Qf(t) ** (-a) * dens(t), 0.0, tc)
    inv_x = integrate_t(lambda t: dens(t) / (Qf(t) * zeta * u ** (-sig) * Qf(t) ** (-a)), 0.0, tc)
    sci = zeta * ph
    inv_x += ph / zeta                 # human tasks: x = zeta
    # CES with sigma = 1/2: R = (int x^(-1) dF)^(-1)
    Rces = 1.0 / inv_x
    Rgrid = frontier_by_grid(prof, A, k, S, n=800)
    return R, Rces, mach, sci, Rgrid

def M_of(prof, A, r):
    """M = E min(Q^-a, r^a) = int_0^{r^a} Pr(Q^-a > y) dy, computed in t = log(1+D)."""
    # Q^-a > r^a  <=>  Q < 1/r  <=> D > A q^{-1}(1/r)
    if r <= 1.0:
        return r ** a
    tc = math.log1p(A * math.expm1(prof.log1p_qinv(1.0 / r)))
    dens = lambda t: p * math.exp(-p * t)
    inner = integrate_t(lambda t: prof.q(math.expm1(t) / A) ** (-a) * dens(t), 0.0, tc)
    return inner + r ** a * math.exp(-p * tc)

random.seed(20261217)
say("Lemma 1: clearing allocation and dual value")
say(f"  {'profile':>6} {'A':>10} {'k':>10} {'S':>6} {'R dual':>14} {'R of alloc':>14} {'machines/k':>11} {'sci/S':>8} {'grid/R':>9}")
worst = 0.0
for i in range(12):
    name = ["head", "fast", "slow"][i % 3]
    A = math.exp(random.uniform(0.0, 6.0)); S = random.uniform(0.3, 1.0)
    k = S * math.exp(random.uniform(-3.0, 9.0))
    R, Rces, mach, sci, Rgrid = allocation_check(profiles[name], A, k, S)
    worst = max(worst, abs(Rces / R - 1), abs(mach / k - 1), abs(sci / S - 1))
    say(f"  {name:>6} {A:10.4g} {k:10.4g} {S:6.3f} {R:14.8g} {Rces:14.8g} {mach / k:11.8f} {sci / S:8.5f} {Rgrid / R:9.6f}")
say(f"  largest relative error (allocation output, machine use, scientist use): {worst:.2e}")
say()
say("Lemma 2: k/M^(1/a) <= R <= 2k/M^(1/a)  (ratio R M^(1/a) / k must lie in [1, 2])")
lo, hi = 10.0, 0.0
for i in range(60):
    name = ["head", "fast", "slow"][i % 3]
    A = math.exp(random.uniform(0.0, 30.0)); S = random.uniform(0.3, 1.0)
    k = S * math.exp(random.uniform(-3.0, 50.0))
    R, u, v = frontier(profiles[name], A, k, S)
    ratio = R * M_of(profiles[name], A, k / S) ** (1.0 / a) / k
    lo, hi = min(lo, ratio), max(hi, ratio)
say(f"  60 random points (log A in [0,30], log(k/S) in [-3,50]): ratio in [{lo:.6f}, {hi:.6f}]")

with open(OUT, "w", encoding="utf-8", newline="\n") as fh:
    fh.write("\n".join(lines) + "\n")
