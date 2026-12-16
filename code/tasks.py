"""Task-based research frontier with machines and scientists.

Model (see the paper, Section 2). Tasks have difficulty D with survivor
B(d) = Pr(D > d) = (1 + d)^(-p).  At knowledge A a machine does task D with
productivity Q = q(D / A); a scientist has productivity one.  Task services are
CES-aggregated with elasticity sigma = 1 - a < 1.  With the scientist wage
normalised to one and machine price u, the unit cost of research is J_A(u)^(1/a),
J_A(u) = E min{1, (u/Q)^a}, and for budgets k, S > 0

    R(A, k, S) = min_u (S + u k) / J_A(u)^(1/a).

The minimiser u* solves Phi_A(u) = k / S with
Phi_A(u) = u^(a-1) E[Q^(-a); Q > u] / Pr(Q < u)  (Lemma 1 of the paper).

All integrals are computed with scipy.integrate.quad after the substitution
t = log(1 + D), under which dF(D) = p exp(-p t) dt.
"""
import math
from scipy.integrate import quad
from scipy.optimize import brentq

A_EXP = 0.5          # a = 1 - sigma
P_TAIL = 2.0 / 13.0  # survivor exponent p


class Profile:
    """Machine productivity q(v): head (1+v)^(-1) up to v0, then a power tail.

    For v > v0:  q(v) = q0(v0) * ((1 + v) / (1 + v0))^(-beta).
    beta = None means the head (1 + v)^(-1) is used everywhere.
    """

    def __init__(self, v0=None, beta=None):
        self.v0 = v0
        self.beta = beta

    def q(self, v):
        if self.beta is None or v <= self.v0:
            return 1.0 / (1.0 + v)
        return (1.0 / (1.0 + self.v0)) * ((1.0 + v) / (1.0 + self.v0)) ** (-self.beta)

    def log1p_qinv(self, u):
        """log(1 + v) where q(v) = u, for 0 < u < 1."""
        if self.beta is None or u >= 1.0 / (1.0 + self.v0):
            return -math.log(u)
        # u = (1+v0)^(-1) ((1+v)/(1+v0))^(-beta)
        return math.log1p(self.v0) + (-math.log(u) - math.log1p(self.v0)) / self.beta


def _cut(prof, A, u):
    """Absolute cutoff difficulty d* = A q^{-1}(u), returned as log(1 + d*)."""
    lv = prof.log1p_qinv(u)           # log(1 + v*)
    v = math.expm1(lv)
    d = A * v
    return math.log1p(d)


def moments(prof, A, u):
    """Return (E1, p_h, J): E[Q^-a; Q>u], Pr(Q<u), J_A(u)."""
    a, p = A_EXP, P_TAIL
    tc = _cut(prof, A, u)
    def integrand(t):
        D = math.expm1(t)
        return prof.q(D / A) ** (-a) * p * math.exp(-p * t)
    # split the range for accuracy: head part, and around the splice point
    pts = [tc]
    if prof.beta is not None:
        ts = math.log1p(A * prof.v0)
        if ts < tc:
            pts = [ts, tc]
    E1, lo = 0.0, 0.0
    for hi in pts:
        if hi > lo:
            n = max(1, int((hi - lo) / 20.0) + 1)
            for i in range(n):
                x0 = lo + (hi - lo) * i / n
                x1 = lo + (hi - lo) * (i + 1) / n
                val, _ = quad(integrand, x0, x1, epsabs=0.0, epsrel=1e-12, limit=400)
                E1 += val
        lo = hi
    ph = math.exp(-p * tc)
    J = ph + u ** a * E1
    return E1, ph, J


def phi_map(prof, A, u):
    E1, ph, _ = moments(prof, A, u)
    return u ** (A_EXP - 1.0) * E1 / ph


def clearing_price(prof, A, r):
    """Unique u* in (0,1) with Phi_A(u*) = r = k/S (Lemma 1)."""
    def f(lu):
        val = phi_map(prof, A, math.exp(lu))
        return (math.log(val) if val > 0.0 else -1e300) - math.log(r)
    lo, hi = -1.0, -1e-9
    while f(lo) < 0.0:
        lo *= 2.0
        if lo < -1400.0:
            raise ValueError("price below range")
    return math.exp(brentq(f, lo, hi, xtol=1e-15, rtol=1e-15, maxiter=500))


def frontier(prof, A, k, S):
    """Return (R, u*, v*) for budgets k, S > 0."""
    u = clearing_price(prof, A, k / S)
    _, _, J = moments(prof, A, u)
    R = (S + u * k) / J ** (1.0 / A_EXP)
    vstar = math.expm1(prof.log1p_qinv(u))
    return R, u, vstar


def frontier_by_grid(prof, A, k, S, n=4000):
    """Direct minimisation of the dual objective on a log grid (cross-check)."""
    best = float("inf")
    for i in range(1, n):
        u = math.exp(-12.0 * i / n)
        _, _, J = moments(prof, A, u)
        best = min(best, (S + u * k) / J ** (1.0 / A_EXP))
    return best


def labeled_allocation(prof, A, k, S, d):
    """Machine and scientist input on task d at the optimum (per unit of F-mass)."""
    R, u, vstar = frontier(prof, A, k, S)
    E1, ph, J = moments(prof, A, u)
    zeta = S / ph                      # scientist input on every human task
    Q = prof.q(d / A)
    if Q > u:
        return zeta * u ** (-(1.0 - A_EXP)) * Q ** (-A_EXP), 0.0
    return 0.0, zeta
