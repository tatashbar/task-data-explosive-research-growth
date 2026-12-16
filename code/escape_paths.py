"""Example of Section 6: fixed-split paths in the two economies of the example.

Laws of motion (paper, Section 2) with phi = 1/5, g = 1, gamma = 4/5, alpha = 1/2,
delta = 0, scientists S = 1, consumption zero, and the fixed split k1 = k0 = K/2:
    dA/dt = A^phi R(A, K/2, 1),   dK/dt = g A^gamma (K/2)^alpha.
State variables x = log A, y = log K; start A = 1, K = 1.
Part 1 reports the ratio R / (A^b k^s S^(1-s)) along the ray k = A^(8/5)
(Lemma 3: bounded above and below).  Part 2 reports the first times at which
log A reaches given levels on the fixed-split path in each economy.
Output: results/escape_paths.out and results/escape_paths_series.csv
(log A on a grid of t in [0, 60], used for the figure of the paper)
"""
import math, os, sys
from scipy.integrate import solve_ivp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tasks import Profile, frontier, A_EXP, P_TAIL

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "escape_paths.out")
lines = []
def say(s=""):
    print(s); lines.append(s)

PHI, G, GAM, ALP = 0.2, 1.0, 0.8, 0.5
V0 = 400.0
worlds = {"fast": Profile(v0=V0, beta=0.5), "slow": Profile(v0=V0, beta=2.0)}
b = P_TAIL / A_EXP

say("Part 1. R / (A^b k^s) on the ray k = A^(8/5), S = 1  (b = 4/13; s = p/(a beta))")
say(f"  {'log A':>6} {'fast (s=8/13)':>16} {'slow (s=2/13)':>16}")
for x in [5, 10, 20, 30, 40, 60]:
    A = math.exp(x); k = math.exp(1.6 * x)
    row = []
    for name, beta in (("fast", 0.5), ("slow", 2.0)):
        s = P_TAIL / (A_EXP * beta)
        R, u, v = frontier(worlds[name], A, k, 1.0)
        row.append(R / (A ** b * k ** s))
    say(f"  {x:6d} {row[0]:16.6f} {row[1]:16.6f}")
say()

def rhs(t, z, prof):
    x, y = z
    A, K = math.exp(x), math.exp(y)
    R, _, _ = frontier(prof, A, K / 2.0, 1.0)
    dx = math.exp((PHI - 1.0) * x) * R
    dy = G * math.exp(GAM * x) * (K / 2.0) ** ALP / K
    return [dx, dy]

levels = [1, 2, 5, 10, 20, 40, 80, 120]
say("Part 2. First time at which log A reaches each level on the fixed-split path")
say("        (start A = 1, K = 1; '-' means not reached by t = 400)")
res = {}
samples = {}
for name, prof in worlds.items():
    times = {}
    def make_event(L):
        ev = lambda t, z, prof=prof: z[0] - L
        ev.terminal = (L == levels[-1]); ev.direction = 1
        return ev
    evs = [make_event(L) for L in levels]
    sol = solve_ivp(rhs, (0.0, 400.0), [0.0, 0.0], args=(prof,), events=evs,
                    rtol=1e-8, atol=1e-10, method="RK45", dense_output=True)
    for L, te in zip(levels, sol.t_events):
        times[L] = te[0] if len(te) else None
    res[name] = (times, sol.t[-1], sol.y[0][-1], sol.message)
    tgrid = [60.0 * i / 240 for i in range(241)]
    samples[name] = [(t, float(sol.sol(t)[0])) for t in tgrid if t <= sol.t[-1]]
    samples[name].append((sol.t[-1], sol.y[0][-1]))
say(f"  {'log A':>6} {'fast':>14} {'slow':>14}")
for L in levels:
    f = res["fast"][0][L]; s = res["slow"][0][L]
    say(f"  {L:6d} {('%.6f' % f) if f is not None else '-':>14} {('%.6f' % s) if s is not None else '-':>14}")
for name in ("fast", "slow"):
    say(f"  {name}: integration ended at t = {res[name][1]:.6f} with log A = {res[name][2]:.4f} ({res[name][3]})")

CSV = os.path.join(os.path.dirname(OUT), "escape_paths_series.csv")
with open(CSV, "w", encoding="utf-8", newline="\n") as fh:
    fh.write("economy,t,logA\n")
    for name in ("fast", "slow"):
        for t, xv in samples[name]:
            fh.write(f"{name},{t:.6f},{xv:.6f}\n")
with open(OUT, "w", encoding="utf-8", newline="\n") as fh:
    fh.write("\n".join(lines) + "\n")
