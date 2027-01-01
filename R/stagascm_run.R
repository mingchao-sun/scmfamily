# Analysis body for the "stagascm" jamovi analysis (multisynth port in multisynth_engine.R).

stagascm_draw_event <- function(st) {
    if (is.null(st)) return(FALSE)
    ok <- !is.na(st$event) & !is.na(st$est)
    x <- st$event[ok]
    yl <- range(c(st$est[ok], st$lower[ok], st$upper[ok]), na.rm = TRUE)
    graphics::plot(x, st$est[ok], type = "n", ylim = yl, xlab = xl("Periods since adoption"),
                   ylab = sprintf(xl("Effect on %s"), st$label), main = xl("Average effect by event time"))
    if (any(!is.na(st$lower[ok])))
        graphics::polygon(c(x, rev(x)), c(st$lower[ok], rev(st$upper[ok])),
                          col = grDevices::adjustcolor("steelblue", 0.25), border = NA)
    graphics::lines(x, st$est[ok], lwd = 2)
    graphics::abline(h = 0, lty = 3)
    graphics::abline(v = -0.5, lty = 3)
    TRUE
}

stagascm_init <- function(self) {
    scm_tr_set(self)
    opts <- self$options
    tbl <- self$results$summary
    add <- function(key, label) tbl$addRow(rowKey = key, values = list(metric = label))
    inf <- fam_opt(opts, "infType", "bootstrap")
    alpha <- fam_opt(opts, "alpha", 0.05)
    levl <- sprintf("%g%%", 100 * (1 - alpha))
    add("att", xl("Average post-treatment effect (ATT)"))
    if (inf != "none") {
        add("se", if (inf == "bootstrap") xl("Standard error (bootstrap)") else xl("Standard error (jackknife)"))
        add("lo", sprintf(xl("%s interval, lower"), levl))
        add("hi", sprintf(xl("%s interval, upper"), levl))
    }
    add("nu", xl("Pooling parameter nu"))
    add("gl2", xl("Pooled pre-treatment imbalance (global L2)"))
    add("sgl2", xl("Global L2, scaled by uniform weights"))
    add("il2", xl("Individual imbalance (L2)"))
    add("sil2", xl("Individual L2, scaled by uniform weights"))
    invisible(NULL)
}

stagascm_run <- function(self, ck = NULL) {
    scm_tr_set(self)
    opts <- self$options
    notes <- self$results$notes
    if (isTRUE(opts$showGuide)) self$results$guide$setContent(fam_guide_html("stagascm"))
    if (isTRUE(opts$showHelp)) self$results$helpText$setContent(fam_notes_html("stagascm"))
    reject <- function(msg) jmvcore::reject(msg)
    if (is.null(opts$outcome) || is.null(opts$unit) || is.null(opts$time) ||
        (is.null(opts$treatInd) && is.null(opts$adoption))) {
        notes$setContent(paste0("<p>", xl("Select an outcome, unit, time, and either a treatment indicator or a first-treated-period variable to begin."), "</p>"))
        return(invisible(NULL))
    }
    data <- self$data
    covars <- as.character(fam_opt(opts, "predictors", character()))

    # ---- build the panel ---------------------------------------------------------------
    tt <- suppressWarnings(as.numeric(as.character(data[[opts$time]])))
    if (anyNA(tt)) reject(xl("The time variable must be numeric (for example a year)."))
    d <- data.frame(u = as.character(data[[opts$unit]]), t = tt, y = as.numeric(data[[opts$outcome]]),
                    stringsAsFactors = FALSE)
    if (!is.null(opts$treatInd))
        d$g <- as.character(data[[opts$treatInd]]) %in% c("1", "TRUE", "true", "yes", "Yes")
    else d$g <- FALSE
    d$a <- if (!is.null(opts$adoption)) suppressWarnings(as.numeric(as.character(data[[opts$adoption]]))) else NA_real_
    cm <- matrix(NA_real_, nrow(data), length(covars), dimnames = list(NULL, covars))
    for (k in covars) cm[, k] <- suppressWarnings(as.numeric(as.character(data[[k]])))
    cc <- stats::complete.cases(d[, c("u", "t", "y")])
    d <- d[cc, , drop = FALSE]
    cm <- cm[cc, , drop = FALSE]
    if (anyDuplicated(d[, c("u", "t")])) reject(xl("Each unit must have one row per period (duplicate unit-time rows found)."))
    times <- sort(unique(d$t))
    units <- sort(unique(d$u))
    Y <- matrix(NA_real_, length(times), length(units), dimnames = list(NULL, units))
    ix <- cbind(match(d$t, times), match(d$u, units))
    Y[ix] <- d$y
    if (anyNA(Y)) reject(xl("The panel is unbalanced: every unit needs a value in every period."))
    cov <- NULL
    if (length(covars) > 0) {
        cov <- array(NA_real_, dim = c(length(times), length(units), length(covars)),
                     dimnames = list(NULL, units, covars))
        for (k in seq_along(covars)) cov[cbind(ix, k)] <- cm[, k]
    }
    if (!is.null(opts$treatInd) && !is.null(opts$adoption))
        fam_warn(self, ".treatSource", xl("Both a treatment indicator and a first treated period are set. The treatment indicator is used."))
    adopt <- vapply(units, function(u) {
        if (!is.null(opts$treatInd)) {
            x <- d$t[d$u == u & d$g]
            if (length(x)) min(x) else NA_real_
        } else {
            x <- d$a[d$u == u]
            x <- x[!is.na(x)]
            if (length(x)) x[1] else NA_real_
        }
    }, 0)
    names(adopt) <- units
    adopt[!is.na(adopt) & adopt > max(times)] <- NA
    if (all(is.na(adopt))) reject(xl("No treated units were found (adoption time inside the sample)."))
    if (any(!is.na(adopt) & !(adopt %in% times)))
        reject(xl("Every adoption time must be one of the observed time periods."))
    early <- units[!is.na(adopt) & adopt <= times[1]]
    if (length(early))
        reject(sprintf(xl("These units are treated in the first period and have no pre-treatment data: %s. If the treatment indicator is already 1 in the first periods, use an indicator that switches from 0 to 1 at adoption."), paste(early, collapse = ", ")))

    # ---- options -----------------------------------------------------------------------
    nu <- if (isTRUE(opts$nuAuto)) NULL else opts$nu
    n_leads <- if (isTRUE(opts$nLeadsAll)) NULL else opts$nLeads
    n_lags <- if (isTRUE(opts$nLagsAll)) NULL else opts$nLags
    fixedeff <- isTRUE(opts$fixedeff)
    tcoh <- isTRUE(opts$timeCohort)

    Z <- NULL
    if (!is.null(cov)) Z <- tryCatch(ms_covariates(cov, times, adopt, sort(units)),
                                     error = function(e) reject(conditionMessage(e)))
    fit <- tryCatch(ms_fit(Y, times, adopt, Z = Z, n_leads = n_leads, n_lags = n_lags, nu = nu,
                           lambda = opts$lambda, fixedeff = fixedeff, time_cohort = tcoh),
                    error = function(e) reject(conditionMessage(e)))

    inf <- fam_opt(opts, "infType", "bootstrap")
    alpha <- fam_opt(opts, "alpha", 0.05)
    set.seed(as.integer(fam_opt(opts, "seed", 1)))
    inf_err <- ""
    sm <- tryCatch(suppressWarnings(
        if (inf == "bootstrap") ms_summary(fit, "bootstrap", n_boot = as.integer(opts$nBoot), alpha = alpha, checkpoint = ck)
        else if (inf == "jackknife") ms_summary(fit, "jackknife", alpha = alpha, checkpoint = ck)
        else ms_summary(fit, "none")),
        error = function(e) { inf_err <<- conditionMessage(e); NULL })
    if (is.null(sm)) {
        sm <- ms_summary(fit, "none")
    }

    nr <- nrow(sm$att)                       # last row = post-treatment average
    treated_names <- sm$groups[-1]
    ntr <- length(treated_names)
    levl <- sprintf("%g%%", 100 * (1 - alpha))
    who_text <- if (tcoh) xl("Balancing weights for each treated adoption cohort are estimated jointly by quadratic programming (osqp).")
                else xl("Balancing weights for each treated unit are estimated jointly by quadratic programming (osqp).")
    exact <- isTRUE(fit$exact)
    unidentified <- exact && is.null(nu)
    mix_text <- if (unidentified)
        xl("The pooling parameter nu is not identified here, because the separate fits already match the pre-treatment outcomes exactly.")
    else jmvcore::format(
        if (tcoh && is.null(nu)) xl("They minimise a mix, set by the pooling parameter nu ({}, chosen automatically from the separate fits), of the imbalance of each treated cohort and of the pooled average.")
        else if (tcoh) xl("They minimise a mix, set by the pooling parameter nu ({}, user-set), of the imbalance of each treated cohort and of the pooled average.")
        else if (is.null(nu)) xl("They minimise a mix, set by the pooling parameter nu ({}, chosen automatically from the separate fits), of the imbalance of each treated unit and of the pooled average.")
        else xl("They minimise a mix, set by the pooling parameter nu ({}, user-set), of the imbalance of each treated unit and of the pooled average."),
        format(signif(fit$nu, 4)))
    resid_text <- if (fixedeff) xl("The imbalance is measured in the residuals after removing time effects (from never-treated units) and unit pre-treatment means.")
                  else xl("The imbalance is measured in the residuals after removing time effects (from never-treated units).")
    span_text <- jmvcore::format(xl("Effects are estimated up to {} periods after adoption, balancing up to {} pre-treatment periods."),
                                 fit$n_leads, fit$n_lags)
    cov_text <- if (length(covars) > 0) paste0("<p>", jmvcore::format(
        xl("Covariates ({}): means over the periods before the earliest adoption, balanced together with the outcomes."),
        paste(covars, collapse = ", ")), "</p>") else ""
    inf_text <- if (inf == "bootstrap") paste0("<p>", jmvcore::format(
            xl("Inference: wild bootstrap ({} replications); {} intervals use bootstrap percentiles."), opts$nBoot, levl), "</p>")
        else if (inf == "jackknife") paste0("<p>", jmvcore::format(
            xl("Inference: jackknife (leave one unit out); {} intervals use the normal approximation."), levl), "</p>")
        else ""
    notes$setContent(paste0(
        "<h3>", xl("Staggered-adoption augmented synthetic control (multisynth)"), "</h3><p>",
        paste(c(who_text, mix_text, resid_text, span_text), collapse = " "), "</p>",
        cov_text, inf_text, "<p>", xl("Estimation follows the R package augsynth (multisynth)."), "</p>"))
    if (exact)
        fam_warn(self, ".exactFit", if (tcoh)
            xl("Every treated cohort can be matched exactly before treatment. The pooling parameter nu then has no effect on the fit, many sets of donor weights fit equally well, and the estimate depends on which of them is chosen. Read the results with caution.")
        else
            xl("Every treated unit can be matched exactly before treatment. The pooling parameter nu then has no effect on the fit, many sets of donor weights fit equally well, and the estimate depends on which of them is chosen. Read the results with caution."))
    if (isFALSE(fit$solved))
        fam_warn(self, ".notSolved", xl("The weights could not be solved to full accuracy. Treat the estimates as approximate."))
    if (nzchar(inf_err))
        fam_warn(self, ".infFailed", jmvcore::format(
            if (inf == "jackknife") xl("Inference could not be computed: {}. Try the wild bootstrap instead.")
            else xl("Inference could not be computed: {}"), inf_err))

    tbl <- self$results$summary
    set <- function(key, v) tbl$setRow(rowKey = key, values = list(value = v))
    set("att", sm$att[nr, 1])
    if (inf != "none" && !nzchar(inf_err)) {
        set("se", sm$se[nr, 1])
        set("lo", sm$lower[nr, 1])
        set("hi", sm$upper[nr, 1])
    }
    tbl$setNote("sample", sprintf(xl("Treated units: %d; never-treated donor units: %d."),
                                  sum(is.finite(fit$data$trt)), sum(!is.finite(fit$data$trt))), init = FALSE)
    if (unidentified)
        tbl$setNote("nu", xl("nu is left blank: it is not identified when the pre-treatment fit is exact."), init = FALSE)
    else {
        tbl$setNote("nu", NULL)
        set("nu", fit$nu)
    }
    set("gl2", fit$global_l2)
    set("sgl2", fit$scaled_global_l2)
    set("il2", fit$ind_l2)
    set("sil2", fit$scaled_ind_l2)
    self$results$units$deleteRows()
    self$results$event$deleteRows()
    self$results$balance$deleteRows()
    self$results$weights$deleteRows()

    for (j in seq_along(treated_names))
        self$results$units$addRow(rowKey = treated_names[j], values = list(
            unit = treated_names[j], att = sm$att[nr, j + 1], se = sm$se[nr, j + 1],
            lower = sm$lower[nr, j + 1], upper = sm$upper[nr, j + 1]))

    for (i in seq_len(nr - 1))
        self$results$event$addRow(rowKey = as.character(sm$event[i]), values = list(
            k = as.integer(sm$event[i]), estimate = sm$att[i, 1], se = sm$se[i, 1],
            lower = sm$lower[i, 1], upper = sm$upper[i, 1]))

    if (!is.null(fit$imbalance_aux)) {
        for (k in rownames(fit$imbalance_aux))
            self$results$balance$addRow(rowKey = k, values = list(covariate = k, average = fit$imbalance_aux[k, 1]))
    }
    if (isTRUE(opts$showWeights)) {
        W <- fit$weights
        gl <- treated_names
        for (j in seq_along(gl)) {
            w <- W[, j]
            nz <- which(abs(w) > 1e-6)
            for (i in nz[order(-w[nz])])
                self$results$weights$addRow(rowKey = paste(gl[j], rownames(W)[i], sep = "|"),
                    values = list(treated = gl[j], donor = rownames(W)[i], weight = w[i]))
        }
    }
    self$results$eventPlot$setState(list(event = sm$event[-nr], est = sm$att[-nr, 1],
                                         lower = sm$lower[-nr, 1], upper = sm$upper[-nr, 1],
                                         label = opts$outcome))
    invisible(NULL)
}
