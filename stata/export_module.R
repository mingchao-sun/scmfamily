# Writes module_results.csv: the module's own numbers, computed from the R code in this repository.
# Run from this folder:  Rscript export_module.R     (needs quadprog, osqp, Matrix, glmnet)
old <- setwd("..")
for (f in c("R/common.R", "R/scm_engine.R", "R/sdid_engine.R", "R/augsynth_engine.R", "R/multisynth_engine.R")) source(f)
out <- list()
put <- function(a, q, v) out[[length(out) + 1]] <<- data.frame(analysis = a, quantity = q, value = sprintf("%.12g", as.numeric(v)))
putw <- function(a, w) for (u in names(w)) put(a, paste0("w:", u), w[[u]])

pp <- read.csv("data/prop99_long.csv")
p <- fam_panel(pp, "cigsale", "state", "year", "California", 1989)
fit <- function(m, ...) fam_fit(m, p$Y, p$treated, p$donors, p$pre, p$post, ...)

# classic SCM: optimised V (jamovi default) and fixed V = identity
cl <- scm_build_panel(pp, "cigsale", "state", "year", "California", 1989)
fo <- scm_fit(cl$Y, treat = "California", pre = cl$pre, post = cl$post, starts = 5, seed = 1)
put("scm_nested", "att", mean(fo$gap[cl$post])); put("scm_nested", "rmspe_pre", fo$rmspe_pre); putw("scm_nested", fo$weights_all)
X <- cl$Y[cl$pre, ]; s <- apply(X, 1, sd); Xs <- (X - rowMeans(X)) / s
dn <- setdiff(colnames(X), "California")
w <- setNames(scm_weights_given_v(Xs[, dn], Xs[, "California"], rep(1, nrow(X))), dn)
gap <- cl$Y[, "California"] - as.vector(cl$Y[, dn] %*% w)
put("scm_fixedv", "att", mean(gap[cl$post])); put("scm_fixedv", "rmspe_pre", sqrt(mean(gap[cl$pre]^2))); putw("scm_fixedv", w)

for (m in c("penalized", "demeaned", "ife", "mc")) {
    f <- fit(m, lambda = 0.01, nfac = 1, mcl = 0.1)
    put(m, "att", f$att); put(m, "rmspe_pre", f$rmspe_pre)
    if (!is.null(f$w)) putw(m, f$w)
}
f <- fit("enet", acv = TRUE)
put("enet", "att", f$att); put("enet", "rmspe_pre", f$rmspe_pre); put("enet", "alpha", f$extra$alpha)
put("enet", "lambda", f$extra$lambda); put("enet", "cv_error", f$extra$cv_error); put("enet", "intercept", f$extra$intercept)
putw("enet", f$w)

# augmented SCM (ridge, cross-validated penalty, one-standard-error rule)
a <- asyn_fit(p$Y, p$times, p$treated, 1989)
put("ascm_ridge", "att", mean(asyn_predict(a, att = TRUE)[p$post])); put("ascm_ridge", "lambda", a$lambda)
putw("ascm_ridge", setNames(a$weights[, 1], rownames(a$weights)))

Ys <- t(p$Y[, c(p$donors, p$treated)]); N0 <- length(p$donors); T0 <- length(p$pre)
put("sdid", "att", sdid_estimate(Ys, N0, T0)); put("sc", "att", sdid_sc_estimate(Ys, N0, T0)); put("did", "att", sdid_did_estimate(Ys, N0, T0))

# staggered adoption: minimum-wage counties, with the settings of the jamovi setup guide
# (unit fixed effects off, time cohorts on, everything else default)
mp <- read.csv("data/mpdta_minwage.csv"); mp$county <- as.character(mp$county)
Ym <- tapply(mp$lemp, list(mp$year, mp$county), sum)
ad <- tapply(mp$first_treat, mp$county, function(z) z[1])
fm <- ms_fit(Ym, as.numeric(rownames(Ym)), ad, fixedeff = FALSE, time_cohort = TRUE)
s <- ms_summary(fm, inf_type = "none")
put("stagascm", "nu", s$nu)
put("stagascm", "att", s$att[is.na(s$event), "Average"]); put("stagascm", "att_event0", s$att[which(s$event == 0), "Average"])

# staggered with unit fits that cannot be exact, so that nu and the weights are well defined:
# Prop 99 with California treated from 1989 and New Hampshire from 1993 (an illustrative date, not a policy)
Yp <- tapply(pp$cigsale, list(pp$year, pp$state), sum)
ap <- setNames(rep(NA_real_, ncol(Yp)), colnames(Yp)); ap["California"] <- 1989; ap["New Hampshire"] <- 1993
f2 <- ms_fit(Yp, as.numeric(rownames(Yp)), ap, fixedeff = FALSE, eps_abs = 1e-8, eps_rel = 1e-8)
s2 <- ms_summary(f2, inf_type = "none")
put("stagascm_p99", "nu", s2$nu)
put("stagascm_p99", "att", s2$att[is.na(s2$event), "Average"]); put("stagascm_p99", "att_event0", s2$att[which(s2$event == 0), "Average"])

setwd(old)
write.csv(do.call(rbind, out), "module_results.csv", row.names = FALSE)
cat("wrote module_results.csv\n")
