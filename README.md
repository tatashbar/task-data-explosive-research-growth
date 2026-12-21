# What Task Data Reveal about Explosive Growth in Automated Research

Tohid Atashbar. Version 1.0, 17 December 2026. Not yet peer reviewed.
DOI: https://doi.org/10.5281/zenodo.25305011 (all versions). Version 1.0: https://doi.org/10.5281/zenodo.25305012

## What this is

A paper (`paper/task_data_explosive_research.pdf`, with its LaTeX source), the programs behind its exact checks,
its tables and its figure (`code/`), and their saved outputs (`results/`).

## Summary

Can observations of a research sector in which machines and scientists share tasks tell whether knowledge will
reach infinity in finite time ("escape") as machines take over research? The paper studies a task-based research
technology with complementary tasks (elasticity of substitution below one), a known distribution of task
difficulty, and machine productivity q(D/A) that falls with difficulty D relative to knowledge A. Compute is
accumulated and is rival between goods and research.

- **Identified set.** Research output, the relative price of compute and the full task-by-task assignment of
  compute and scientists, observed on a set of states, identify q exactly up to the hardest relative difficulty
  that machines perform there, and nothing beyond it (Theorem 1). That range is finite whenever knowledge is
  bounded away from zero and compute per scientist is bounded; an explicit bound is given (Proposition 1).
- **Escape criterion.** If the share of tasks harder than d is of order d^(-p)(log d)^(-z) and machine
  productivity is of order v^(-beta)(log log v)^m, research behaves like A^b k^s S^(1-s) at high compute per
  scientist, with b = p/(1-sigma) and s = p/((1-sigma)beta) (Lemma 3). With research A' = A^phi R and goods
  g A^gamma k0^alpha, escape is impossible under every allocation if phi + b + s gamma/(1-alpha) < 1, feasible
  by a fixed split (under a further tail condition) if it exceeds one, and decided by an integral test in z and
  m at equality (Theorem 2).
- **Identical observations, opposite outcomes.** When phi + b < 1 < phi + gamma/(1-alpha), for any bounded
  observation set and any productivity on the observed range, two continuations reproduce every observation; with one a fixed split escapes from every
  initial state, with the other no allocation escapes (Theorem 3). At the critical sum, for a particular logarithmic factor in
  the difficulty tail, the two can share the power tail and differ only by a factor (log log v)^m. The minimum time to reach high knowledge is bounded in
  the first economy and unbounded in the second.

Limits. The results concern feasibility, not the choices of a planner or of markets. Observations are exact;
nothing is claimed for noisy data. The difficulty distribution is known and productivity depends on relative
difficulty only. Tails have the stated power-logarithmic form. The numerical example is constructed and is not
evidence about any laboratory. The closest earlier work is Jones, Hermle, Jones, Korinek, Tonetti and McCrory
(2026, Appendix C), who note, in a model with exogenous growth of compute, that when the research tasks on which AI improves
most slowly are also the hardest, the path coincides with the path under uniform improvement until AI performs
every faster-improving task; the paper gives
the exact identified set and a sharp escape criterion with accumulated rival compute. The derivation of a
Cobb-Douglas form from Pareto tails parallels Jones (2005). The last section of the paper lists which statements
are proved and which are computed.

## How to run

Python 3.11.0 with NumPy, SciPy, mpmath and SymPy (`requirements.txt`). From any folder:

    python3 -I code/exponents.py
    python3 -I code/frontier_checks.py
    python3 -I code/observational_equivalence.py
    python3 -I code/escape_paths.py

(On Windows, `py -3 -I` in place of `python3 -I`; give the path to the program.) Together they take under a
minute. `code/README.md` gives the output files, the run times and the statements of the paper that each
program supports. To rebuild the paper: `pdflatex task_data_explosive_research.tex`, three times, in `paper/`;
the figure is drawn in the source with pgfplots, and the reference list is written out in the source, so no
bibliography program is needed.

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of two AI systems, Astra 6.3 (OpenAI)
and Claude Fable 5.2 (Anthropic), under the author's direction and step-by-step guidance. The author chose the
problem, directed the work at each stage, decided which results to pursue and set the standards of verification.
Under that direction the AI systems were used to derive and check the proofs, to write the programs, to run the
computations and to draft the text. The author has read the statements of the results and followed the overall
structure of the proofs, but has not checked every argument line by line. The line-by-line verification was
delegated to a second AI system, Claude Fable 5.2, which checked the arguments separately and corrected them
where needed. The author is responsible for the content and for any errors. The results have not yet been peer
reviewed.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its Executive
Board, or IMF management.

## Licence

Paper, saved outputs and text: CC BY 4.0. Programs: MIT License. See `LICENSE`.

## How to cite

Atashbar, T. (2026). *What Task Data Reveal about Explosive Growth in Automated Research.* Version 1.0, 17 December 2026. https://doi.org/10.5281/zenodo.25305011 (all versions); https://github.com/tatashbar/task-data-explosive-research-growth.

> This repository is part of the **experiments** I run in [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio) using different AI models. I choose each problem, propose an approach, and guide the work step by step. I follow the main reasoning and decide whether to accept it, reject it, or suggest an alternative. I generally review the text and code at a high level, looking more closely when needed. So if you ask me about a specific detail later, I'll probably need to revisit it to refresh my memory. Any errors are mine. The results have not yet been peer reviewed.
