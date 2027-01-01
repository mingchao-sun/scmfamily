# scmfamily 1.0.2 (2027-01-01)

Follow-up to the jamovi library review of 1.0.1.

- **Conformal intervals.** A limit is no longer reported when it is only the end of the search grid. The search is widened first; a limit that still cannot be bounded is left blank with a table note, and panels with 20 periods or fewer get no interval. Intervals that lay inside the grid are unchanged. On the California example the Demeaned, Elastic-Net and Interactive Fixed Effects intervals of 1.0.1 were grid ends and are now blank. Augmented Synthetic Control keeps the numbers of *augsynth* and notes the periods whose limits lie on the edge of the grid.
- A failed placebo or uncertainty step no longer removes an estimate: Compare keeps the method and warns, and the classic placebo test leaves out the failing donor and warns.
- Staggered: a warning when both treatment variables are set.
- Staggered: numeric unit codes (such as `county` in the minimum-wage example) and ID variables can now be used as Unit.
- Staggered: fixed a solver error when a treated unit was matched exactly before treatment (for example the minimum-wage counties one by one).
- Staggered: when every treated unit or cohort is matched exactly, the estimate depends on which of many equally good weights is chosen. A warning says so, and an automatically chosen nu is left blank.
- Staggered: weights not solved within the solver's iteration limit are solved again with a higher one (Prop 99 with two treated states: ATT -3.847 becomes -3.856); a warning appears if that still fails.
- The start-up prompt shows as soon as an analysis is opened; the classic analysis has a Method text instead of an empty Notes heading.
- Settings that have no effect are greyed out.
- The remaining guide strings are translated.
- Bayesian Synthetic Control has a Random seed option (default 1, so results are unchanged).
- Number of factors and posterior draws are whole numbers; the Matrix Completion penalty is limited to 0.0001-1.
- Removed the old icon copy and the stylesheet script.

# scmfamily 1.0.1 (2026-12-28)

Follow-up to the jamovi library review of 1.0.0. No option is renamed and no estimate changes.

- Interactive Fixed Effects no longer declares a Donor weights table that is always empty.
- Augmented Synthetic Control and Compare Estimators grey out settings that do not apply.
- The Method text, start-up prompts and failure messages are translated into Japanese and Simplified Chinese.
- The pre-fit filtered row of the classic placebo test has its final label from the start.
- `testthat` is listed under Suggests; unused translation entries are removed.

# scmfamily 1.0.0 (2026-11-14)

First release. Eleven analyses in the menu group SCM:

- **Synthetic Control** (Abadie, Diamond and Hainmueller, 2010): predictor weights by nested optimisation, in-space placebo test, robustness checks (leave-one-out, treatment timing, pre-period length, in-time placebo). Same code as the standalone `synthcontrol` module.
- **Penalized Synthetic Control**, **Demeaned Synthetic Control**, **Elastic-Net Synthetic Control**, **Bayesian Synthetic Control**, **Interactive Fixed Effects (GSC)**, **Matrix Completion**: permutation (placebo) inference with a pre-fit filter, optional conformal inference where it applies.
- **Synthetic Difference-in-Differences**: port of the R package *synthdid*; SDID, SC and DID estimators, covariates, placebo, bootstrap and jackknife standard errors, several treated units. Reproduces the package exactly.
- **Augmented Synthetic Control**: port of the single-period part of *augsynth*; ridge augmentation with cross-validated penalty, covariates, unit fixed effects, conformal, jackknife+ and jackknife inference. Reproduces the package exactly.
- **Staggered Augmented Synthetic Control**: port of *multisynth*; partial pooling, unit fixed effects, time cohorts, covariates, wild bootstrap and jackknife inference. Reproduces the package exactly.
- **Compare Estimators**: runs up to nine of the estimators on the same panel (outcomes only) and reports ATT, pre- and post-treatment fit, optional uncertainty measures, an overlay of the counterfactual paths, the gaps and the ATT of each method. The numbers equal those of the stand-alone analyses run with their defaults.
- Covariates in Synthetic Control, Penalized, Demeaned, Augmented, Staggered Augmented SC (pre-treatment means) and in Interactive Fixed Effects and SDID (time-varying regressors).
- Every analysis offers *Method notes* and *Data and setup guide* (Output section, last box on each screen).
- Four example datasets: California Proposition 99 (with and without covariates), West Germany reunification, minimum wage and teen employment (staggered adoption).
- Long computations yield to jamovi so that they can be stopped.
- Input checks with specific messages: unbalanced panels, duplicate rows, non-numeric time, unknown excluded donors, first treated period that is not an observed period, too few pre-treatment periods.
- Verified against reference implementations where they exist: Demeaned (*augsynth*), Interactive Fixed Effects (*gsynth*), Matrix Completion (*MCPanel*), Penalized (*pensynth*). Matrix Completion now estimates the fixed effects jointly with the low-rank matrix, as in the paper. Elastic-Net now solves the paper's objective (glmnet's internal scaling had changed the ridge part) and chooses alpha and the penalty by the paper's cross-validation over donors. Penalized SC scales the outcomes by the SD across donors. The Bayesian sampler uses a numerically stable draw and standardised data.
