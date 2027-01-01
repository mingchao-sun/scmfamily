* Staggered adoption augmented SC ("multisynth", Ben-Michael, Feller and Rothstein 2022) on the
* minimum-wage counties: time cohorts, time effects only, pooling parameter nu chosen from the
* data. A second, illustrative case on Prop 99 (California from 1989, New Hampshire from 1993)
* has fits that cannot be exact, so nu is well defined there. Independent implementation in Mata (projected gradient instead of the OSQP solver).
version 16
include scm_mata.do

mata:
// weights of all cohorts: min nu/(2 np d J^2) ||sum_k (x_k - Xk'w_k)||^2
//                           + (1-nu)/(2 ns J) sum_k ||x_k - Xk'w_k||^2 / nd_k,   w_k >= 0, sum = n_k
// x_k and Xk are right-aligned in d columns (cohorts have different numbers of pre years)
pointer(real colvector) colvector ms_solve(pointer(real matrix) colvector X, real matrix x, real colvector n,
                                            real colvector nd, real scalar nu, real scalar np, real scalar ns)
{
    pointer(real colvector) colvector w, y, wn
    real matrix z, r
    real rowvector total, grad
    real scalar J, d, k, it, t, tn, L, maxd, restart
    J = rows(n)
    d = cols(x)
    w = J(J, 1, NULL); y = J(J, 1, NULL); wn = J(J, 1, NULL)
    L = 0
    for (k = 1; k <= J; k++) {
        w[k] = &(J(rows(*X[k]), 1, n[k] / rows(*X[k])))
        y[k] = w[k]
        L = max((L, max(symeigenvalues(cross(*X[k], *X[k])))))
    }
    L = L * (nu / (np * d * J) + (1 - nu) / (ns * J * min(nd)))
    t = 1
    for (it = 1; it <= 200000; it++) {
        total = J(1, d, 0)
        r = J(J, d, 0)
        for (k = 1; k <= J; k++) {
            r[k, .] = x[k, .] - (*y[k])' * (*X[k])
            total = total + r[k, .]
        }
        maxd = 0
        restart = 0
        for (k = 1; k <= J; k++) {
            grad = nu / (np * d * J^2) * total + (1 - nu) / (ns * J * nd[k]) * r[k, .]
            wn[k] = &(proj_simplex(*y[k] + (*X[k]) * grad' / L, n[k]))
            maxd = max((maxd, max(abs(*wn[k] - *w[k]))))
            restart = restart + (*y[k] - *wn[k])' * (*wn[k] - *w[k])
        }
        tn = (1 + sqrt(1 + 4 * t * t)) / 2
        for (k = 1; k <= J; k++) {
            if (restart > 0) y[k] = wn[k]
            else y[k] = &(*wn[k] + ((t - 1) / tn) * (*wn[k] - *w[k]))
            w[k] = wn[k]
        }
        t = (restart > 0 ? 1 : tn)
        if (maxd < 1e-13) break
    }
    printf("{txt}  solver iterations: %g\n", min((it, 200000)))
    return(w)
}


// Yw: units x years; g: first treated year (missing = never); y1: first year of the panel
void staggered(string scalar name, real matrix Yw, real colvector g, real scalar y1)
{
    real colvector never, cohorts, n, nd, tau, nrm, avg, wk
    real matrix R, x, A, imb
    pointer(real matrix) colvector X, don, units_
    pointer(real colvector) colvector w
    real scalar J, d, nlead, k, Tk, col, e0, last, nu, global_l2, ind_l2
    real colvector tau0

    never = selectindex(g :>= .)
    cohorts = uniqrows(select(g, g :< .))
    J = rows(cohorts)
    last = max(cohorts)
    d = last - y1                             // years before the last adoption
    nlead = y1 + cols(Yw) - last              // years from the last adoption to the end
    R = Yw :- mean(Yw[never, .])              // residuals from the never-treated mean of each year
    x = J(J, d, 0); X = J(J, 1, NULL); n = J(J, 1, 0); nd = J(J, 1, 0); don = J(J, 1, NULL); units_ = J(J, 1, NULL)
    for (k = 1; k <= J; k++) {
        Tk = cohorts[k] - y1
        units_[k] = &(selectindex(g :== cohorts[k]))
        n[k] = rows(*units_[k])
        nd[k] = Tk
        don[k] = &(selectindex((g :>= .) :| (g :> cohorts[k] + nlead)))
        A = J(rows(*don[k]), d, 0)
        A[., (d - Tk + 1)..d] = R[*don[k], 1..Tk]
        X[k] = &(A * 1)
        x[k, (d - Tk + 1)..d] = colsum(R[*units_[k], 1..Tk])
    }
    // step 1: separate fit (nu = 0) gives the automatic nu and the normalising constants
    w = ms_solve(X, x, n, nd, 0, 1, 1)
    imb = J(J, d, 0)
    for (k = 1; k <= J; k++) imb[k, .] = x[k, .] - (*w[k])' * (*X[k])
    avg = mean(imb)'
    nrm = sqrt(rowsum(imb:^2))
    nu = sqrt(sum(avg:^2)) / mean(nrm)
    global_l2 = sqrt(sum(avg:^2)) / sqrt(d)
    ind_l2 = sqrt(mean(rowsum(imb:^2) :/ rowsum(imb :!= 0)))
    printf("{txt}  separate fit: global L2 %g, individual L2 %g\n", global_l2, mean(nrm))
    // step 2: partially pooled fit
    w = ms_solve(X, x, n, nd, nu, global_l2^2, ind_l2^2)
    tau = J(J, 1, 0); tau0 = J(J, 1, 0)
    for (k = 1; k <= J; k++) {
        wk = *w[k] / sum(*w[k])
        e0 = cohorts[k] - y1 + 1                                   // first treated column
        tau0[k] = mean(Yw[*units_[k], e0]) - mean(Yw[never, e0]) - wk' * R[*don[k], e0]
        for (col = e0; col < e0 + nlead; col++)
            tau[k] = tau[k] + (mean(Yw[*units_[k], col]) - mean(Yw[never, col]) - wk' * R[*don[k], col]) / nlead
    }
    post(name, "nu", nu)
    post(name, "att", sum(n :* tau) / sum(n))
    post(name, "att_event0", sum(n :* tau0) / sum(n))
}
end

* minimum-wage counties, time cohorts (the setup guide's settings)
import delimited "../data/mpdta_minwage.csv", clear varnames(1)
capture confirm string variable first_treat
if !_rc destring first_treat, replace
keep county year lemp first_treat
quietly reshape wide lemp, i(county first_treat) j(year)
mata: staggered("stagascm", st_data(., ("lemp2003", "lemp2004", "lemp2005", "lemp2006", "lemp2007")), st_data(., "first_treat"), 2003)

* Prop 99, California from 1989 and New Hampshire from 1993 (illustrative)
load_p99
keep id state year cigsale
quietly reshape wide cigsale, i(id state) j(year)
gen first_treat = 1989 if state == "California"
replace first_treat = 1993 if state == "New Hampshire"
mata: staggered("stagascm_p99", st_data(., "cigsale" :+ strofreal(1970..2000)), st_data(., "first_treat"), 1970)
