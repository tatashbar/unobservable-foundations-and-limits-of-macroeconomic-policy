# The Unobservable Foundations and Limits of Macroeconomic Policy: Joint Identification of Natural Interest Rates, Potential Output, Fiscal Capacity, and Optimal Stabilization

Tohid Atashbar. Version 1.0, 23 December 2026. Not yet peer reviewed.

DOI (all versions): [10.5281/zenodo.25574584](https://doi.org/10.5281/zenodo.25574584). Version 1.0: [10.5281/zenodo.25574585](https://doi.org/10.5281/zenodo.25574585).

This is ongoing work. For the most recent version, check https://github.com/tatashbar/unobservable-foundations-and-limits-of-macroeconomic-policy.

The Limits of Economic Policy — Research Series, Paper IX. The papers of the series are work in progress; for the most recent version of each, check its GitHub repository:

- Paper I: [The Limits of Economic Reform: Political Implementability, Private Information, and Credible Compensation](https://github.com/tatashbar/limits-of-economic-reform), DOI 10.5281/zenodo.25374272
- Paper II: [The Limits of Rational Expectations: Belief Misspecification, Equilibrium Robustness, Learning, and Welfare](https://github.com/tatashbar/limits-of-rational-expectations), DOI 10.5281/zenodo.25374124
- Paper III: [The Limits of Policy Counterfactuals: Partial Identification, Strategic Interaction, and Optimal Experimentation](https://github.com/tatashbar/limits-of-policy-counterfactuals), DOI 10.5281/zenodo.25372833
- Paper IV: [The Limits of Economic Aggregation: Heterogeneous Agents, Policy Switching, and Sharp Approximation Bounds](https://github.com/tatashbar/limits-of-economic-aggregation), DOI 10.5281/zenodo.25400047
- Paper V: [The Predictive Limits of Nash Equilibrium: Learning, Information, and Equilibrium Selection](https://github.com/tatashbar/predictive-limits-of-nash-equilibrium), DOI 10.5281/zenodo.25400049
- Paper VI: [The Limits of Market Stability: General Equilibrium and Optimal Price Adjustment under Information Delays](https://github.com/tatashbar/limits-of-market-stability), DOI 10.5281/zenodo.25400051
- Paper VII: [The Limits of Mechanism Design: Communication Constraints, Payment Caps, and Welfare in Multi-Item Auctions](https://github.com/tatashbar/limits-of-mechanism-design), DOI 10.5281/zenodo.25400054
- Paper VIII: [The Limits of AI and the Value of Human Judgment in Economic Policy](https://github.com/tatashbar/limits-of-ai-and-the-value-of-human-judgment), DOI 10.5281/zenodo.25435012
- Paper IX (this repository): [The Unobservable Foundations and Limits of Macroeconomic Policy: Joint Identification of Natural Interest Rates, Potential Output, Fiscal Capacity, and Optimal Stabilization](https://github.com/tatashbar/unobservable-foundations-and-limits-of-macroeconomic-policy), DOI 10.5281/zenodo.25574584
- Paper X: [The Distributional Foundations and Limits of Macroeconomic Policy: Household Heterogeneity, Wealth–Earnings Dependence, and Optimal Monetary and Fiscal Policy](https://github.com/tatashbar/distributional-foundations-and-limits-of-macroeconomic-policy), DOI 10.5281/zenodo.25574816
- Paper XI: [The Limits of Monetary Diagnosis: When the Gaps Are Unknown but the Policy Is Clear. Natural Interest Rates, Potential Output, and Fiscal Capacity under Debt-Service Feedback](https://github.com/tatashbar/limits-of-monetary-diagnosis), DOI 10.5281/zenodo.25577768

If a policymaker knew the exact probability law of everything that has happened in an economy, would this settle whether the interest rate is above its natural level, whether output is below potential, how much debt can be repaid, and which policy is best? We study the question in constructed economies, whose numbers are chosen and not estimated. In the first, two economies with the same history and preferences disagree about the signs of the rate gap and the output gap, the direction of small policy changes, and whether the same outlay can be financed. In the second, exact responses to small one-year changes of the interest rate and of government purchases are known as well. The best larger policy still raises both instruments in one economy and lowers both in the other; its size follows from a chosen feature of demand. For a choice without further data we compute the unique lottery that minimizes the largest regret. In the worst case over a family of smooth economies, no finite number of noisy small trials improves on it, although enough trials separate any fixed pair. For a class of models we count the measurements that a policy question needs. These are variants of known ideas on observational equivalence, extrapolation and decisions under ambiguity. Several proofs are computer-assisted and use interval arithmetic. The paper has not yet been peer reviewed.

## Contents

- `paper/`: the text (`unobservable_foundations_of_macroeconomic_policy.pdf`) and its source. Annex A treats a simpler economy in which all prices are quoted at the same time.
- `programs/`: the programs that the proofs use, floating-point comparisons, a README that says what each one establishes, and the saved output. `additional_checks/` holds one further check, `annex_reform_rebates.py`, for Proposition 34.
- `SHA256SUMS`: checksums of all files.

## A short check

```
cd programs
python verify.py
```

This needs only Python; the programs were run with version 3.11.0. The last line should be `ALL FIFTEEN MODULES PASSED`.

To rebuild the PDF, run `pdflatex` three times on `paper/unobservable_foundations_of_macroeconomic_policy.tex`.

## What is checked exactly and what is not

All numbers in the text describe constructed economies. They are chosen and not estimated. The certifying programs verify inequalities with exact rational numbers and intervals that are rounded outward. Three programs use floating point and are comparisons only. The arguments that connect the inequalities with the theorems are written proofs. No program tests the statements about noisy trials. The section "How this work was carried out" and the last appendix of the text say which results rest on which programs. No proof has been formally verified.

## How this work was carried out

The modeling work in this text was carried out by the author with the use of three AI systems, Astra 6.3 (OpenAI), Claude Fable 5.2 and Claude Opus 5.6 (both Anthropic), along with his own AI modeling tool, Economic Modeling Studio ("The Studio"), https://github.com/tatashbar/Economic-Modeling-Studio, under the author's direction and step-by-step guidance. The author chose the problem, directed the work at each stage, decided which results to pursue and set the standards of verification. Under that direction the results, their proofs, the programs and the first version of the text were obtained with Astra. Separate checks were then made with Claude Opus 5.6 and Claude Fable 5.2. Claude Opus 5.6 went through the proofs in separate readings, one for each part of the text, reran the programs and put the present text together. The decisions on what the readings found and the last check of the text were made with Claude Fable 5.2. The author has read the statements of the results and followed the overall structure of the proofs, but has not checked every argument line by line. The line-by-line verification was delegated to Claude Opus 5.6, which checked the arguments in separate readings and corrected them where needed; the outcome was checked with Claude Fable 5.2. The author is responsible for the content and for any errors. The results have not yet been peer reviewed.

See the section of that name in the text for the checks that were made and the corrections that followed.

The views expressed in this text are those of the author and do not necessarily represent the views of the IMF, its Executive Board, or IMF management.

## Licence

Text and saved outputs: CC BY 4.0. Programs: MIT. See `LICENSE`.

## How to cite

Atashbar, T. (2026). *The Unobservable Foundations and Limits of Macroeconomic Policy. Joint Identification of Natural Interest Rates, Potential Output, Fiscal Capacity, and Optimal Stabilization.* Version 1.0, 23 December 2026. https://doi.org/10.5281/zenodo.25574584 (all versions); https://github.com/tatashbar/unobservable-foundations-and-limits-of-macroeconomic-policy. See `CITATION.cff`.
