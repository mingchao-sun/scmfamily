* Penalized SC (Abadie and L'Hour 2021, lambda = 0.01) and demeaned SC (Ferman and Pinto 2021).
* Independent implementation in Mata; demeaned SC is also solved with synth on demeaned outcomes.
version 16
include scm_mata.do

mata:
load_p99()
T0 = rows(pre)
X = Y[pre, .]
// penalized: each pre-year divided by its SD across the donors
s = sqrt(diagonal(variance(X[., dn]')))
Xs = X :/ s
x1 = Xs[., tr]
X0 = Xs[., dn]
d = colsum((X0 :- x1):^2)'
w = simplex_qp(2 * cross(X0, X0), -2 * cross(X0, x1) + 0.01 * d)
path = Y[., dn] * w
gap = Y[., tr] - path
post("penalized", "att", mean(gap[post_]))
post("penalized", "rmspe_pre", sqrt(mean(gap[pre]:^2)))
post_w("penalized", units[dn], w)
// demeaned: deviations from each state's own pre-treatment mean
mu = mean(Y[pre, .])
Yc = Y :- mu
B = Yc[pre, dn]
a = Yc[pre, tr]
w = simplex_qp(2 * cross(B, B), -2 * cross(B, a))
gap = Y[., tr] - (Yc[., dn] * w :+ mu[tr])
post("demeaned", "att", mean(gap[post_]))
post("demeaned", "rmspe_pre", sqrt(mean(gap[pre]:^2)))
post_w("demeaned", units[dn], w)
// weights of each predictor in the synth check below: synth divides every predictor by its
// SD across all states, so V = that variance undoes the scaling
v = diagonal(variance(Yc[pre, .]'))'
st_local("v", invtokens(strofreal(v / sum(v), "%18.15f")))
end

* the same demeaned estimator through synth
load_p99
quietly levelsof id if state == "California", local(trid)
bysort id: egen double mu = mean(cond(year < 1989, cigsale, .))
gen double dm = cigsale - mu
xtset id year
local preds ""
forvalues y = 1970/1988 {
    local preds "`preds' dm(`y')"
}
quietly synth dm `preds', trunit(`trid') trperiod(1989) customV(`v') keep("results/synth_demeaned.dta") replace
use "results/synth_demeaned.dta", clear
gen double gap = _Y_treated - _Y_synthetic
quietly summarize gap if _time >= 1989 & !missing(_time)
mata: post("demeaned_synth", "att", st_numscalar("r(mean)"))
