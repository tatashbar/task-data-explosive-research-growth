# Programs

Python 3.11.0 with NumPy 2.4.2, SciPy 1.17.1, mpmath 1.3.0 and SymPy 1.14.0. Run from any folder, for example
`python3 -I code/exponents.py` (on Windows `py -3 -I`, with the path to the program). Each program writes its
output to `results/`; two runs give identical files. Run times on a desktop computer.

| Program | Output | Run time | Supports |
|---|---|---|---|
| `tasks.py` | (module) | - | Research frontier, clearing price and labeled allocation of Lemma 1, used by the others |
| `exponents.py` | `exponents.out` | 5 s | Exact exponent algebra: the balanced ray in the proof of Theorem 2 (Delta = 0); Delta, s and the critical z and m of the example (Section 6) |
| `frontier_checks.py` | `frontier_checks.out` | 6 s | Lemma 1 (the clearing allocation uses exactly the budgets and attains the dual value) and Lemma 2 (the ratio R M^(1/a)/k lies in [1, 2]) at random states |
| `observational_equivalence.py` | `observational_equivalence.out` | 8 s | Section 6: the certified bound of Proposition 1(a) on the observation set, exact agreement of the three profiles on a grid of it (Theorem 1), Table 1 |
| `escape_paths.py` | `escape_paths.out`, `escape_paths_series.csv` | 20 s | Section 6: the ratio R/(A^b k^s) along a ray (Lemma 3), Table 2 and Figure 1 (fixed-split paths) |

The numbers produced by `frontier_checks.py`, `observational_equivalence.py` and `escape_paths.py` are computed
with numerical quadrature and a standard integrator; they illustrate the theorems, which are proved in the paper.
