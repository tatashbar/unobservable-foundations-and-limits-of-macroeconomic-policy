# Programs

Numbers refer to the text in `../paper`. Only the standard library of Python is needed. The programs were run with Python 3.11.0. Run the programs with assertions enabled, that is, without `-O`.

```
python verify.py
```

This starts the fifteen programs of this folder one after the other, in separate processes. Every program stops with an error if an inequality fails. The last line should be

```
ALL FIFTEEN MODULES PASSED
```

The expected output is in `results.txt`.

| Program | What it establishes | Arithmetic |
| --- | --- | --- |
| `bounds.py`, `core.py` | libraries: intervals, logarithm, roots; formulas of the economy | exact |
| `large_news.py` | Theorem 1(a): smallest historical rebate; Lemma 5; Theorem 2: slack of the normal cells and capacities | exact |
| `stabilization.py` | Theorem 1(b), (c): spread, gap and signs of the welfare derivatives over both menus | exact |
| `support.py` | rebates with additional policies (Proposition 16); the condition for mixed years in Theorem 2(b) | exact |
| `thresholds.py` | Proposition 9, Corollary 2; rebates of the tax pilot (Proposition 11) | exact |
| `cuts.py` | tables for other legal limits (Proposition 10); cutoffs in Annex A | exact |
| `employment.py` | the table in Proposition 15; not a proof of Proposition 13 | exact |
| `nonlinear.py` | Theorem 3: the six optima, their uniqueness, rebates, spread and gap | exact |
| `policy_bounds.py` | Propositions 21 and 22; Theorem 4(a): prior, lottery and value | exact |
| `continuum.py` | the curvature bound and the losses on the wrong side in the proof of Theorem 4 | exact |
| `independent_sides.py` | Theorem 4(b): the two other corners; the bracket in Proposition 23 | exact |
| `frontier.py` | Annex A, Propositions 30 to 32 and 34; a second bound for Lemma 7 | exact |
| `sensitivity.py` | Annex A, Propositions 37 and 38 | exact |
| `direct.py` | rebuilds the numbers of Theorem 1 | floating point |
| `crosscheck.py` | rebuilds the numbers of Annex A | floating point |
| `reproduce_joint.py` | rebuilds the six optima of Theorem 3 | floating point |
| `additional_checks/annex_reform_rebates.py` | the rebates of the two reforms in Proposition 34 | exact, printed in decimals |

"Exact" means closed intervals with exact rational endpoints that are rounded outward after every operation. The floating-point programs are comparisons and are not part of a proof. No program proves a theorem alone: each verifies inequalities that a written proof uses.

The program in `additional_checks` is not started by `verify.py`. It imports `core.py` and `bounds.py` from this folder:

```
cd additional_checks
PYTHONPATH=.. python annex_reform_rebates.py
```

In the Windows command prompt write `set PYTHONPATH=..` on a line of its own first. The expected output is in `additional_checks/expected.txt`.

## Differences from the programs as they were rerun

Before this repository was put together, sixteen programs were run again on a second machine, and all 276 lines of output agreed with the stored ones. One of them, `benchmark.py`, belongs to material that is not in the text. It is left out here, and its line is removed from `verify.py` and its output from `results.txt`. The other programs are unchanged. In their comments and printed lines they use an older numbering: "Proposition 7.3" is Theorem 4(a), and "appendix A" is Annex A.
