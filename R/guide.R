# "Data and setup guide": short usage notes shown at the top of each analysis when the
# option "Data and setup guide" is ticked. Each guide names the sample dataset to open,
# the exact variable settings for it, and the data layout the analysis expects.

fam_guide_table <- function(rows) {
    paste0("<table style='border-collapse:collapse;margin:4px 0 8px 0'>",
           "<tr><th style='text-align:left;padding:2px 14px 2px 0;border-bottom:1px solid #999'>", xl("Field"), "</th>",
           "<th style='text-align:left;padding:2px 0;border-bottom:1px solid #999'>", xl("Set to"), "</th></tr>",
           paste0("<tr><td style='padding:2px 14px 2px 0'>", vapply(names(rows), xl, ""), "</td><td style='padding:2px 0'>",
                  unlist(rows), "</td></tr>", collapse = ""),
           "</table>")
}

fam_guide_layout <- function(extra = NULL) {
    paste0(
        xl("<h4>Data layout</h4>"),
        xl("<p>One row per unit and period (long format). Illustrative example:</p>"),
        "<table style='border-collapse:collapse;margin:4px 0 8px 0'>",
        xl("<tr><th style='padding:2px 14px 2px 0;text-align:left;border-bottom:1px solid #999'>unit</th>"),
        xl("<th style='padding:2px 14px 2px 0;text-align:left;border-bottom:1px solid #999'>year</th>"),
        xl("<th style='padding:2px 14px 2px 0;text-align:left;border-bottom:1px solid #999'>outcome</th>"),
        xl("<th style='padding:2px 0;text-align:left;border-bottom:1px solid #999'>covariate</th></tr>"),
        "<tr><td>A</td><td>1988</td><td>90.1</td><td>5.2</td></tr>",
        "<tr><td>A</td><td>1989</td><td>88.7</td><td>5.3</td></tr>",
        "<tr><td>B</td><td>1988</td><td>101.4</td><td>6.0</td></tr>",
        "<tr><td>B</td><td>1989</td><td>102.2</td><td>6.1</td></tr></table>",
        "<ul>",
        xl("<li><b>Balanced panel</b>: every unit is observed in every period, with no duplicate unit-period rows and no missing outcomes.</li>"),
        xl("<li><b>Variable types in jamovi</b>: set the unit variable to Nominal (or ID) and the time variable to Continuous (a numeric year or period index); the outcome and covariates are Continuous.</li>"),
        xl("<li>The first treated period must be one of the observed time values, and there must be at least two pre-treatment periods and two never-treated donor units.</li>"),
        extra,
        "</ul>")
}

fam_guide_sample <- list(
    prop99 = list(
        "Dataset" = "<b>California Proposition 99</b>",
        "Outcome" = "cigsale", "Unit" = "state", "Time" = "year",
        "Treated unit" = "California", "First treated period" = "1989"),
    prop99cov = list(
        "Dataset" = "<b>California Proposition 99 (with covariates)</b>",
        "Outcome" = "cigsale", "Unit" = "state", "Time" = "year",
        "Treated unit" = "California", "First treated period" = "1989",
        "Covariates" = "lnincome, beer, age15to24, retprice"),
    germany = list(
        "Dataset" = "<b>West Germany reunification</b>",
        "Outcome" = "gdp", "Unit" = "country", "Time" = "year",
        "Treated unit" = "West Germany", "First treated period" = "1990",
        "Covariates" = "infrate, trade, schooling, industry (some years are missing, which is fine here)")
)

fam_guide_raw <- function(key) {
    S <- fam_guide_sample
    head <- function(title, intro) paste0("<h3>", title, xl(": data and setup</h3><p>"), intro, "</p>")
    sec <- function(title, body) paste0("<h4>", title, "</h4>", body)
    out <- switch(key,

    scm = paste0(
        head(xl("Synthetic Control"), xl("Classic synthetic control (Abadie, Diamond and Hainmueller, 2010) for one treated unit and a pool of untreated donors.")),
        sec(xl("Sample data"), paste0(
            fam_guide_table(S$prop99),
            xl("<p>Leave <i>Predictors</i> empty to match on pre-treatment outcomes, or open the dataset <b>with covariates</b> and add lnincome, beer, age15to24 and retprice: their pre-treatment means (or median / last value, see <i>Predictor summary</i>) are then matched.</p>"),
            xl("<p>A second example is <b>West Germany reunification</b>: outcome gdp, unit country, time year, treated unit West Germany, first treated period 1990; covariates such as trade and industry can be added (their missing years are skipped).</p>"))),
        fam_guide_layout(),
        sec(xl("Options worth knowing"), paste0(
            xl("<ul><li><b>Exclude donors</b>: comma-separated units removed from the donor pool (for example states with similar policies).</li>"),
            xl("<li><b>In-space placebo test</b> reruns the method on every donor to get permutation p-values; the robustness checks (leave-one-out, treatment timing, pre-period length, in-time placebo) need no extra data.</li></ul>"))))
    ,

    penalized = paste0(
        head(xl("Penalized Synthetic Control"), xl("Abadie and L'Hour (2021): simplex weights with a penalty that favours donors close to the treated unit.")),
        sec(xl("Sample data"), paste0(
            fam_guide_table(S$prop99),
            xl("<p>With covariates, add lnincome, beer, age15to24 and retprice. Another example is <b>West Germany reunification</b>: outcome gdp, unit country, time year, treated unit West Germany, first treated period 1990, covariates trade and industry.</p>"))),
        fam_guide_layout(xl("<li><b>Covariates</b> enter through their pre-treatment means (missing years are skipped), standardised and balanced with the outcomes; <i>Covariate weight</i> sets the weight of the whole block (0 = ignore, 1 = equal to the outcomes).</li>")),
        sec(xl("Options worth knowing"), xl("<ul><li><b>Penalty lambda</b>: 0 gives the plain synthetic control; larger values favour similar donors. Try a few values.</li><li><b>Permutation inference</b> reruns the method on each donor; the pre-fit filter drops donors that fit badly before the treatment.</li></ul>")))
    ,

    demeaned = paste0(
        head(xl("Demeaned Synthetic Control"), xl("Ferman and Pinto (2021): simplex weights fitted to outcomes after removing each unit's pre-treatment mean, so donors can match trends when levels differ.")),
        sec(xl("Sample data"), paste0(
            fam_guide_table(S$prop99),
            xl("<p>Optionally open the <b>with covariates</b> version and add lnincome, beer, age15to24 and retprice (pre-treatment means, see <i>Covariate weight</i>).</p>"),
            xl("<p>A second example is <b>West Germany reunification</b>: outcome gdp, unit country, time year, treated unit West Germany, first treated period 1990; covariates such as trade and industry can be added (their missing years are skipped).</p>"))),
        fam_guide_layout(),
        sec(xl("Options worth knowing"), xl("<ul><li>Use this version when the treated unit has a very different level from the donors but a similar trend.</li><li><b>Permutation inference</b> and the optional conformal inference are available.</li></ul>")))
    ,

    ascm = paste0(
        head(xl("Augmented Synthetic Control"), xl("Ben-Michael, Feller and Rothstein (2021): synthetic control weights plus a ridge regression correction. This analysis follows the R package <i>augsynth</i>.")),
        sec(xl("Sample data"), paste0(
            fam_guide_table(S$prop99),
            xl("<p>For covariates open the <b>with covariates</b> dataset, or <b>West Germany reunification</b> (settings: gdp, country, year, West Germany, 1990; covariates infrate, trade, schooling, industry).</p>"))),
        fam_guide_layout(xl("<li><b>Covariates</b> are averaged over the pre-treatment periods (missing values omitted) and balanced together with the outcomes, or residualised if you tick that option.</li><li><b>Additional treated units</b> (comma-separated) are averaged with the main treated unit; they must be treated in the same period.</li>")),
        sec(xl("Options worth knowing"), xl("<ul><li><b>Ridge penalty</b>: chosen by cross-validation unless you untick that option.</li><li><b>Inference</b>: conformal (default), time jackknife+ or leave-one-unit-out jackknife.</li><li><b>Unit fixed effects</b> demeans each unit by its pre-treatment mean.</li></ul>")))
    ,

    enet = paste0(
        head(xl("Elastic-Net Synthetic Control"), xl("Doudchenko and Imbens (2016): unrestricted weights (may be negative, need not sum to one) with an intercept, fitted by elastic net.")),
        sec(xl("Sample data"), paste0(fam_guide_table(S$prop99),
            xl("<p>A second example is <b>West Germany reunification</b>: outcome gdp, unit country, time year, treated unit West Germany, first treated period 1990. This analysis uses the outcome only.</p>"))),
        fam_guide_layout(xl("<li>This analysis uses the outcome only; it has no covariate option.</li>")),
        sec(xl("Options worth knowing"), xl("<ul><li><b>Choose alpha by cross-validation</b> (on by default) picks alpha and the penalty jointly, as in the paper; switch it off to fix <b>Mixing alpha</b> (0 = ridge, 1 = lasso). The selected alpha, penalty and intercept are reported.</li><li>With few pre-treatment periods the estimate can be unstable; compare with the simplex-weight methods.</li></ul>")))
    ,

    bscm = paste0(
        head(xl("Bayesian Synthetic Control"), xl("Kim, Lee and Gupta (2020): horseshoe-shrinkage regression of the treated outcome on the donors; the ATT comes with a 95% credible interval.")),
        sec(xl("Sample data"), paste0(fam_guide_table(S$prop99),
            xl("<p>A second example is <b>West Germany reunification</b>: outcome gdp, unit country, time year, treated unit West Germany, first treated period 1990. This analysis uses the outcome only.</p>"))),
        fam_guide_layout(xl("<li>This analysis uses the outcome only; it has no covariate option.</li>")),
        sec(xl("Options worth knowing"), xl("<ul><li><b>Posterior draws</b>: more draws give smoother intervals but take longer.</li><li>The weights table shows posterior-mean coefficients; they need not be non-negative or sum to one.</li></ul>")))
    ,

    ife = paste0(
        head(xl("Interactive Fixed Effects (GSC)"), xl("Xu (2017): two-way fixed effects and latent factors estimated from the donor pool, with optional time-varying covariates.")),
        sec(xl("Sample data"), paste0(fam_guide_table(S$prop99),
            xl("<p>Set <i>Number of factors (r)</i> to 1 or 2 and compare several values.</p>"),
            xl("<p>A second example is <b>West Germany reunification</b>: gdp, country, year, West Germany, 1990, with no covariates (its covariates have missing years, so they cannot be used here).</p>"))),
        fam_guide_layout(xl("<li><b>Covariates</b> are time-varying regressors with one coefficient for all units. They must be observed in <b>every period for every unit</b> and must not be affected by the treatment. The sample datasets have no covariate that satisfies this (the gaps in income, beer and age, and the price response of retprice), so run the sample without covariates and use your own panel for covariates.</li>")),
        sec(xl("Options worth knowing"), xl("<ul><li>The number of factors cannot exceed the number of pre-treatment periods minus 2.</li><li>Conformal inference is available.</li></ul>")))
    ,

    mc = paste0(
        head(xl("Matrix Completion"), xl("Athey, Bayati, Doudchenko, Imbens and Khosravi (2021): the treated unit's post-treatment outcomes are imputed from a low-rank matrix plus unit and time effects.")),
        sec(xl("Sample data"), paste0(fam_guide_table(S$prop99),
            xl("<p>A second example is <b>West Germany reunification</b>: outcome gdp, unit country, time year, treated unit West Germany, first treated period 1990. This analysis uses the outcome only.</p>"))),
        fam_guide_layout(xl("<li>This analysis uses the outcome only; it has no covariate option.</li>")),
        sec(xl("Options worth knowing"), xl("<ul><li><b>Nuclear-norm penalty</b> is relative to the largest singular value; try several values.</li><li>No donor weights are reported because the estimator is not a weighted average of donors.</li></ul>")))
    ,

    sdid = paste0(
        head(xl("Synthetic Difference-in-Differences"), xl("Arkhangelsky, Athey, Hirshberg, Imbens and Wager (2021). This analysis is a port of the R package <i>synthdid</i> and reproduces it.")),
        sec(xl("Sample data"), paste0(fam_guide_table(S$prop99),
            xl("<p>Another example is <b>West Germany reunification</b>: gdp, country, year, West Germany, 1990.</p>"))),
        fam_guide_layout(xl("<li><b>Additional treated units</b>: units treated in the same first period, comma-separated. With one treated unit only the placebo standard error is available; the bootstrap and jackknife need several treated units.</li><li><b>Covariates</b> must be observed in every period for every unit and must not respond to the treatment. The sample datasets have none that qualify, so run them without covariates.</li>")),
        sec(xl("Options worth knowing"), xl("<ul><li><b>Estimator</b>: SDID, synthetic control or difference-in-differences within the same framework, for comparison.</li><li>Unit weights (omega) and time weights (lambda) are reported, with the effect curve for the post-treatment periods.</li><li>Standard errors can be slow (placebo with 200 replications takes about half a minute on the sample, much longer with covariates): try 20 replications first.</li></ul>")))
    ,

    stagascm = paste0(
        head(xl("Staggered Augmented Synthetic Control"), xl("Ben-Michael, Feller and Rothstein (2022): several units adopt the treatment at different times. This analysis follows the <i>multisynth</i> function of the R package <i>augsynth</i>.")),
        sec(xl("Sample data"), paste0(
            fam_guide_table(list("Dataset" = xl("<b>Minimum wage and teen employment (staggered)</b>"), "Outcome" = xl("lemp"), "Unit" = xl("county"), "Time" = "year",
                                 "First treated period" = xl("first_treat (blank for never-treated counties)"),
                                 "Treatment indicator" = xl("leave empty (or use <i>treated</i> instead of first_treat)"),
                                 "Covariates (optional)" = xl("lpop"),
                                 "Unit fixed effects" = xl("<b>off</b> (2004 counties have a single pre-treatment year)"),
                                 "Aggregate units by adoption time" = xl("<b>on</b> (otherwise 191 treated counties each get their own weights)"),
                                 "Inference" = xl("wild bootstrap"))))),
        sec(xl("Data layout"), paste0(
            xl("<p>Long format with one row per unit and period, as above, plus <b>either</b> a variable with each unit's first treated period (blank for never-treated units) <b>or</b> a 0/1 treatment indicator that switches from 0 to 1 at adoption and stays 1.</p><ul>"),
            xl("<li>The panel must be balanced, with at least two never-treated donor units.</li>"),
            xl("<li>Adoption times must be observed periods, and no unit may be treated in the first period.</li>"),
            xl("<li>Periods after the last adoption are dropped from the pre-treatment window; units adopting in that last period count as treated in the final period.</li>"),
            xl("<li>Covariates are averaged over the periods before the earliest adoption.</li></ul>"))),
        sec(xl("Options worth knowing"), xl("<ul><li><b>Pooling parameter nu</b>: chosen automatically unless you untick that option; 0 fits each unit separately and 1 only balances the pooled average.</li><li>With many treated units, prefer the wild bootstrap; the jackknife refits the model once per unit.</li></ul>")))
    ,

    compare = paste0(
        head(xl("Compare Estimators"), xl("Runs several of the module's estimators on the same panel and shows their estimates, fit and counterfactual paths side by side. It uses pre-treatment outcomes only.")),
        sec(xl("Sample data"), paste0(fam_guide_table(S$prop99),
            xl("<p>A second example is <b>West Germany reunification</b>: outcome gdp, unit country, time year, treated unit West Germany, first treated period 1990.</p>"),
            xl("<p>Under <i>Methods to Compare</i> tick the estimators to include. Synthetic Control, Demeaned, Augmented and SDID are ticked by default.</p>"))),
        fam_guide_layout(xl("<li>This analysis has no covariate option: every method uses the pre-treatment outcomes only. For covariates use the analysis of the method itself.</li>")),
        sec(xl("Options worth knowing"), paste0(xl("<ul><li><b>Method Settings</b> hold the one setting per method that matters most (penalty, number of factors, and so on); everything else follows the defaults of the method's own analysis.</li>"),
            xl("<li><b>Method-specific uncertainty</b> adds a permutation p-value, a conformal p-value, a placebo standard error or a credible interval, depending on the method. This can take several minutes.</li>"),
            xl("<li>The estimates equal those of the stand-alone analyses run with their defaults.</li></ul>")))),

    stop("Unknown guide: ", key))
    out
}

# Adds where to open the example data after the introduction.
fam_guide_html <- function(key) {
    x <- fam_guide_raw(key)
    sub("</p>", paste0("</p>", xl("<p><i>Open the sample data from File &gt; Open &gt; Data Library &gt; Synthetic Control Family; the library lists each data set by the bold name below.</i></p>")), x, fixed = TRUE)
}
