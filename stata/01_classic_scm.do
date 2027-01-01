* Classic synthetic control (Abadie, Diamond and Hainmueller 2010): California Proposition 99.
* Predictors: the outcome in every pre-treatment year. Reference command: synth.
version 16
include scm_mata.do

load_p99
quietly levelsof id if state == "California", local(trid)
local preds ""
local ones ""
forvalues y = 1970/1988 {
    local preds "`preds' cigsale(`y')"
    local ones "`ones' 1"
}

* (a) V chosen by synth's nested optimiser   (b) V fixed to the identity, so the weights are unique
foreach spec in nested fixedv {
    load_p99
    if "`spec'" == "nested" local opt "nested allopt"
    else local opt "customV(`ones')"
    quietly synth cigsale `preds', trunit(`trid') trperiod(1989) `opt' keep("results/synth_`spec'.dta") replace
    use "results/synth_`spec'.dta", clear
    gen double gap = _Y_treated - _Y_synthetic
    quietly summarize gap if _time >= 1989 & !missing(_time)
    mata: post("scm_`spec'", "att", st_numscalar("r(mean)"))
    gen double gap2 = gap^2
    quietly summarize gap2 if _time <= 1988
    mata: post("scm_`spec'", "rmspe_pre", sqrt(st_numscalar("r(mean)")))
    keep if !missing(_Co_Number)
    keep _Co_Number _W_Weight
    rename _Co_Number id
    tempfile w
    quietly save `w'
    load_p99
    keep id state
    quietly duplicates drop
    quietly merge 1:1 id using `w', keep(match) nogenerate
    mata: post_w("scm_`spec'", st_sdata(., "state"), st_data(., "_W_Weight"))
}

* (c) the fixed-V problem again with the high-precision solver in Mata (synth's own quadratic
* programming routine stops earlier, which shows in the first decimals of the weights)
mata:
load_p99()
X = Y[pre, .]
Xs = (X :- mean(X')') :/ sqrt(diagonal(variance(X')))
X0 = Xs[., dn]
x1 = Xs[., tr]
w = simplex_qp(2 * cross(X0, X0), -2 * cross(X0, x1))
gap = Y[., tr] - Y[., dn] * w
post("scm_fixedv_mata", "att", mean(gap[post_]))
post("scm_fixedv_mata", "rmspe_pre", sqrt(mean(gap[pre]:^2)))
post_w("scm_fixedv_mata", units[dn], w)
end
