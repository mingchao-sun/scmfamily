# Analysis body for the "ascm" jamovi analysis. Uses the augsynth port in augsynth_engine.R.

# Rows that depend only on the options are created in .init().
ascm_init <- function(self) {
    scm_tr_set(self)
    opts <- self$options
    tbl <- self$results$summary
    add <- function(key, label) tbl$addRow(rowKey = key, values = list(metric = label))
    inf <- fam_opt(opts, "infType", "conformal")
    alpha <- fam_opt(opts, "alpha", 0.05)
    lvl <- sprintf("%g%%", 100 * (1 - alpha))
    add("att", xl("Average post-treatment effect (ATT)"))
    if (inf == "jackknife") add("se", xl("Standard error (jackknife)"))
    if (inf == "jackknife+") {
        add("lo", sprintf(xl("%s interval, lower (time jackknife+)"), lvl))
        add("hi", sprintf(xl("%s interval, upper (time jackknife+)"), lvl))
    }
    if (inf == "conformal") add("p", xl("p-value, average effect = 0 (conformal)"))
    add("pre", xl("RMSPE, pre-treatment"))
    add("post", xl("RMSPE, post-treatment"))
    if (identical(opts$progfunc, "ridge")) add("lambda", xl("Ridge penalty (lambda)"))
    add("l2", xl("Pre-treatment L2 imbalance"))
    add("sl2", xl("L2 imbalance, scaled by uniform weights"))
    invisible(NULL)
}

ascm_run <- function(self, ck = NULL) {
    scm_tr_set(self)
    opts <- self$options
    notes <- self$results$notes
    if (isTRUE(opts$showGuide)) self$results$guide$setContent(fam_guide_html("ascm"))
    if (isTRUE(opts$showHelp)) self$results$helpText$setContent(fam_notes_html("ascm"))
    if (is.null(opts$outcome) || is.null(opts$unit) || is.null(opts$time) ||
        is.null(opts$treatedUnit) || !nzchar(opts$treatedUnit)) {
        notes$setContent(paste0("<p>", xl("Select an outcome, a unit identifier, a time variable and a treated unit to begin."), "</p>"))
        return(invisible(NULL))
    }
    reject <- function(msg) jmvcore::reject(msg)
    splitlist <- function(s) {
        v <- trimws(strsplit(if (is.null(s)) "" else s, ",", fixed = TRUE)[[1]])
        v[nzchar(v)]
    }
    excl <- splitlist(opts$donorExclude)
    extra <- splitlist(opts$extraTreated)
    main <- opts$treatedUnit
    treated <- unique(c(main, extra))
    if (any(treated %in% excl)) reject(xl("A treated unit cannot also be excluded from the donor pool."))
    covars <- as.character(fam_opt(opts, "predictors", character()))

    pan <- tryCatch(
        fam_panel(self$data, opts$outcome, opts$unit, opts$time, main, opts$treatmentTime, excl, covars),
        error = function(e) reject(conditionMessage(e)))
    bad <- setdiff(treated, colnames(pan$Y))
    if (length(bad) > 0) reject(sprintf(xl("Unknown treated unit(s): %s"), paste(bad, collapse = ", ")))
    times <- pan$times
    t_int <- opts$treatmentTime
    t0 <- length(pan$pre)
    tpost <- length(pan$post)
    t_final <- t0 + tpost

    lam <- NULL
    if (!isTRUE(opts$lambdaAuto)) lam <- opts$lambda
    progfunc <- opts$progfunc
    scm <- isTRUE(opts$scm)
    if (progfunc == "none" && !scm) reject(xl("Without ridge augmentation the synthetic control weights are required."))

    Z <- NULL
    if (!is.null(pan$cov))
        Z <- tryCatch(asyn_covariates(pan$cov, times, t_int, colnames(pan$Y)),
                      error = function(e) reject(conditionMessage(e)))

    args <- list(Y = pan$Y, times = times, treated = treated, t_int = t_int, Z = Z,
                 progfunc = progfunc, scm = scm, fixedeff = isTRUE(opts$fixedeff))
    if (progfunc == "ridge") {
        args$min_1se <- isTRUE(opts$min1se)
        if (!is.null(lam)) args$lambda <- lam
        if (!is.null(Z)) args$residualize <- isTRUE(opts$residualize)
    }
    fit <- tryCatch(do.call(asyn_fit, args), error = function(e) reject(conditionMessage(e)))

    att <- asyn_predict(fit, att = TRUE)
    y_tr <- colMeans(cbind(fit$data$X, fit$data$y)[fit$data$trt == 1, , drop = FALSE])
    path <- asyn_predict(fit, att = FALSE)
    post_idx <- (t0 + 1):t_final
    att_avg <- mean(att[post_idx])

    # ---- inference ---------------------------------------------------------------------
    inf <- fam_opt(opts, "infType", "conformal")
    alpha <- fam_opt(opts, "alpha", 0.05)
    set.seed(as.integer(fam_opt(opts, "seed", 1)))
    se_vec <- lb <- ub <- pv <- rep(NA_real_, t_final + 1)
    inf_err <- ""
    edge <- logical(0)
    if (inf != "none") {
        res <- tryCatch(switch(inf,
            conformal = asyn_conformal_inf(fit, alpha = alpha, type = opts$conformalType,
                                           ns = as.integer(opts$nPerm), grid_size = as.integer(opts$gridSize),
                                           checkpoint = ck),
            "jackknife+" = asyn_time_jackknife_plus(fit, alpha = alpha, checkpoint = ck),
            jackknife = asyn_jackknife_se(fit, checkpoint = ck)),
            error = function(e) { inf_err <<- conditionMessage(e); NULL })
        if (!is.null(res)) {
            if (!is.null(res$se)) se_vec <- res$se
            if (!is.null(res$lb)) lb <- res$lb
            if (!is.null(res$ub)) ub <- res$ub
            if (!is.null(res$p_val)) pv <- res$p_val
            if (!is.null(res$edge)) edge <- res$edge
        }
    }
    method_text <- if (progfunc != "ridge")
        xl("Simplex synthetic control weights fitted by quadratic programming with osqp, with no outcome-model correction.")
    else jmvcore::format(if (is.null(lam))
        xl("Simplex synthetic control weights (fitted by quadratic programming with osqp) are bias-corrected by a ridge regression of post-treatment outcomes on pre-treatment outcomes; the ridge penalty is chosen by leave-out cross-validation over pre-treatment periods (lambda = {}).")
    else xl("Simplex synthetic control weights (fitted by quadratic programming with osqp) are bias-corrected by a ridge regression of post-treatment outcomes on pre-treatment outcomes; the ridge penalty is fixed by the user (lambda = {})."),
        format(signif(fit$lambda, 6)))
    sentences <- c(method_text,
        if (!scm) xl("Uniform weights replace the synthetic control weights."),
        if (isTRUE(opts$fixedeff)) xl("Unit fixed effects: outcomes are demeaned by their pre-treatment means."))
    cov_text <- if (length(covars) > 0) paste0("<p>", jmvcore::format(
        if (isTRUE(opts$residualize) && progfunc == "ridge")
            xl("Covariates ({}): pre-treatment means, regressed out of the pre-treatment outcomes (residualised).")
        else xl("Covariates ({}): pre-treatment means, standardised to the scale of the outcomes and balanced together with them."),
        paste(covars, collapse = ", ")), "</p>") else ""
    notes_txt <- paste0(
        "<h3>", xl("Augmented synthetic control"), "</h3><p>", paste(sentences, collapse = " "), "</p>",
        cov_text, "<p>", xl("Estimation follows the R package augsynth."), "</p>")
    notes$setContent(notes_txt)
    if (nzchar(inf_err))
        fam_warn(self, ".infFailed", jmvcore::format(xl("Inference could not be computed: {}"), inf_err))

    tbl <- self$results$summary
    set <- function(key, v) tbl$setRow(rowKey = key, values = list(value = v))
    set("att", att_avg)
    if (inf != "none" && !nzchar(inf_err)) {
        if (inf == "jackknife") set("se", se_vec[t_final + 1])
        if (inf == "jackknife+" && is.finite(lb[t_final + 1]) && is.finite(ub[t_final + 1])) {
            set("lo", lb[t_final + 1])
            set("hi", ub[t_final + 1])
        }
        if (inf == "conformal") set("p", pv[t_final + 1])
    }
    pre_gap <- att[seq_len(t0)]
    set("pre", sqrt(mean(pre_gap^2)))
    set("post", sqrt(mean(att[post_idx]^2)))
    if (progfunc == "ridge") set("lambda", fit$lambda)
    set("l2", fit$l2_imbalance)
    set("sl2", fit$scaled_l2_imbalance)
    tbl$setNote("sample", sprintf(xl("Donors: %d; treated units: %d; pre-treatment periods: %d; post-treatment periods: %d."),
                                  sum(fit$data$trt == 0), sum(fit$data$trt == 1), t0, tpost), init = FALSE)

    self$results$weights$deleteRows()
    self$results$balance$deleteRows()
    self$results$effects$deleteRows()
    w <- fit$weights[, 1]
    for (u in names(sort(w, decreasing = TRUE))[sort(w, decreasing = TRUE) != 0 & abs(sort(w, decreasing = TRUE)) > 1e-8])
        self$results$weights$addRow(rowKey = u, values = list(unit = u, weight = w[[u]]))

    if (!is.null(Z)) {
        tr <- fit$data$trt == 1
        zt <- colMeans(Z[tr, , drop = FALSE])
        zs <- as.vector(t(Z[!tr, , drop = FALSE]) %*% fit$weights)
        for (k in seq_along(covars))
            self$results$balance$addRow(rowKey = covars[k],
                values = list(predictor = covars[k], treated = zt[k], synthetic = zs[k]))
    }

    tq <- times[pan$post]
    for (j in seq_along(tq)) {
        i <- t0 + j
        self$results$effects$addRow(rowKey = as.character(tq[j]), values = list(
            time = as.character(tq[j]), estimate = att[i], se = se_vec[i], lower = lb[i], upper = ub[i], p = pv[i]) |> nonan())
    }
    if (any(edge))
        self$results$effects$setNote("edge", jmvcore::format(
            xl("In these periods a conformal limit lies on the edge of the search grid, so the true limit is further out or does not exist: {}. With {} pre-treatment periods the smallest attainable p-value is about {}."),
            paste(times[pan$post][edge], collapse = ", "), t0, format(round(1 / (t0 + 1), 3))), init = FALSE)
    if (isTRUE(opts$showPath)) {
        pt <- self$results$pathTable
        pt$deleteRows()
        for (i in seq_along(times))
            pt$addRow(rowKey = as.character(times[i]),
                      values = list(time = as.character(times[i]), treated = y_tr[i],
                                    synthetic = path[i], gap = att[i]))
    }
    t0_time <- times[pan$post[1]]
    self$results$pathsPlot$setState(list(times = times, treated = unname(y_tr), path = unname(path),
                                         t0 = t0_time, label = opts$outcome))
    self$results$gapsPlot$setState(list(times = times, gap = unname(att), placebo = list(),
                                        t0 = t0_time, label = opts$outcome))
    invisible(NULL)
}
