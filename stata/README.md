# Reproducing the module's estimates in Stata

These do-files recompute the point estimates of `scmfamily` in Stata and set them beside the module's
own numbers.

## Running

Tested with StataNow 19 (the files declare `version 16`). Two community commands are needed:

```stata
cd "path/to/scmfamily/stata"
do 00_install.do     // synth and sdid, once
do run_all.do
```

`module_results.csv` (the module's numbers) is included, so R is not needed. To regenerate it from
the R code of this repository: `Rscript export_module.R`.
Output: `results/comparison.csv` and `results/reproduction.log`.

## How independent each check is

| File | Analysis | Stata side |
|---|---|---|
| 01 | Synthetic Control | `synth` (community command), plus the fixed-V problem in Mata |
| 07 | Synthetic DiD, SC, DiD | `sdid` (community command) |
| 02 | Penalized and Demeaned SC | Mata written for this check; Demeaned also through `synth` |
| 03 | Augmented SC (ridge) | Mata |
| 04 | Elastic-Net SC | Mata (coordinate descent) |
| 05 | Interactive Fixed Effects | Mata |
| 06 | Matrix Completion | Mata (same algorithm, written again) |
| 08 | Staggered Augmented SC | Mata (projected gradient instead of OSQP) |

The Mata programs were written for this module from the same definitions as the R code. They catch
coding and numerical errors, not a wrong reading of a method. `synth` and `sdid` are fully
independent implementations.

## What agrees and what does not

Data: California Proposition 99 unless stated; default settings.

| Analysis | Module ATT | Stata ATT | Note |
|---|---|---|---|
| Synthetic DiD / SC / DiD | -15.604 / -19.620 / -27.349 | same | `sdid` |
| Penalized | -22.261 | -22.261 | weights agree to 1e-7 |
| Demeaned | -11.109 | -11.109 | `synth` gives -11.064, see below |
| Augmented (ridge) | -15.953 | -15.953 | same cross-validated penalty |
| Elastic-Net | -22.803 | -22.803 | penalty taken from the module |
| Interactive Fixed Effects | -13.891 | -13.891 | |
| Matrix Completion | -20.052 | -20.052 | |
| Classic SC, V = identity | -19.747 | -19.747 (Mata), -19.846 (`synth`) | see below |
| Classic SC, V optimised | -19.514 | -19.481 (`synth`) | V is found by numerical search and is not unique |
| Staggered, Prop 99 two states | -3.856 | -3.856 | see below |
| Staggered, minimum wage | -0.0243 | -0.0270 | see below |

**`synth` precision.** With V fixed the donor weights solve a strictly defined quadratic programme.
The Mata solver and the module agree to all printed digits; the routine inside `synth` stops earlier,
which moves the ATT by about 0.1.

**Staggered, Prop 99.** California is treated from 1989 and New Hampshire from 1993. The second date
is only for illustration, it is not a policy. On this outcome scale OSQP does not finish within its
default 4000 iterations, so the module (from 1.0.2) solves again with a higher limit; the R package
`augsynth` keeps the unfinished solution and gives -3.847.

**Staggered, minimum wage (the module's example).** With several hundred donor counties every cohort
can be matched exactly, so the imbalance of the separate fits is zero up to solver error. The pooling
parameter nu is then **not identified**: many donor weights fit equally well, and the two programs
pick different ones. The module warns about this and leaves nu blank. The numbers in
`comparison.csv` (nu 1.00 against 0.97) are two ratios of solver errors and mean nothing.

## Not covered

* Bayesian SC: a Gibbs sampler, so two programs cannot give the same draws.
* Inference (placebo tests, conformal intervals, standard errors).
* Covariates, and the Compare analysis (it calls the estimators above).
* Elastic-Net: the search over penalties. The cross-validation error is checked at the chosen one.
