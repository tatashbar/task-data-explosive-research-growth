"""Exact algebra behind Theorem 2 and the examples (SymPy, rational arithmetic).

1. On the ray K = exp(kappa x) l(x) with l = H^(-1/(1-alpha+s)), and Delta = 0,
   the knowledge rate exp((phi - 1 + b + s kappa) x) l^s H and the capital rate
   l^(-(1-alpha)) both equal H^((1-alpha)/(1-alpha+s)).
2. Exponents of the example of Section 6 (power version) and of the critical
   version: Delta, the admissible interval for s, the critical z and m.
Output: results/exponents.out
"""
import os
import sympy as sp

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "exponents.out")
lines = []
def say(s=""):
    print(s); lines.append(s)

x, H = sp.symbols("x H", positive=True)
al, s, kap, b, phi = sp.symbols("alpha s kappa b phi", positive=True)
ex_l = -1 / (1 - al + s)              # l = H^ex_l
ex_know = s * ex_l + 1                # knowledge rate l^s H
ex_cap = -(1 - al) * ex_l             # capital rate l^-(1-alpha)
ex_target = (1 - al) / (1 - al + s)
say("1. Balanced ray at Delta = 0 (exponents of H)")
say(f"   knowledge-rate exponent minus target exponent: {sp.simplify(ex_know - ex_target)}")
say(f"   capital-rate exponent minus target exponent:   {sp.simplify(ex_cap - ex_target)}")
say()

R = sp.Rational
a, p = R(1, 2), R(2, 13)
PHI, GAM, ALP = R(1, 5), R(4, 5), R(1, 2)
B = p / a
KAP = GAM / (1 - ALP)
say("2. Example parameters: a = 1/2, p = 2/13, phi = 1/5, gamma = 4/5, alpha = 1/2")
say(f"   b = p/a = {B},  kappa = gamma/(1-alpha) = {KAP}")
s_crit = (1 - PHI - B) / KAP
s_max = 1 - B / KAP
say(f"   critical s = (1 - phi - b)/kappa = {s_crit}  (beta = p/(a s) = {p / (a * s_crit)})")
say(f"   tail dominance kappa(1-s) > b holds for s < {s_max}  (beta > {p / (a * s_max)})")
for beta in [R(1, 2), R(1), R(2)]:
    sv = p / (a * beta)
    D = PHI + B + sv * KAP - 1
    say(f"   beta = {beta}: s = {sv}, Delta = phi + b + s kappa - 1 = {D}, kappa(1-s) - b = {KAP * (1 - sv) - B}")
say()
z, m = sp.symbols("z m", real=True)
sv = p / a  # beta = 1
e1 = (1 - ALP) * z / (a * (1 - ALP + sv))
e2 = (1 - ALP) * m * sv / (1 - ALP + sv)
say("3. Critical version (beta = 1, Delta = 0): w(x) = x^e1 (log x)^e2")
say(f"   e1 = {sp.simplify(e1)},  e2 = {sp.simplify(e2)}")
say(f"   e1 = 1 at z = {sp.solve(sp.Eq(e1, 1), z)[0]};  at that z, e2 > 1 iff m > {sp.solve(sp.Eq(e2, 1), m)[0]}")

with open(OUT, "w", encoding="utf-8", newline="\n") as fh:
    fh.write("\n".join(lines) + "\n")
