* Elastic-net synthetic control (Doudchenko and Imbens 2016). Coordinate descent in Mata for
*   sum_t (y_t - mu - x_t'w)^2 + lambda * ( (1-alpha)/2 * ||w||^2 + alpha * ||w||_1 )
* alpha and lambda are taken from module_results.csv. The weights, the fit and the donor
* cross-validation error at that penalty are recomputed; the search over penalties is not.
version 16
include scm_mata.do

import delimited "module_results.csv", clear varnames(1)
quietly summarize value if analysis == "enet" & quantity == "alpha"
scalar a_en = r(mean)
quietly summarize value if analysis == "enet" & quantity == "lambda"
scalar l_en = r(mean)

mata:
// returns (mu \ w)
real colvector enet_cd(real matrix X, real colvector y, real scalar a, real scalar lam)
{
    real matrix Xc, G
    real colvector w, c, Gw
    real rowvector mx
    real scalar p, j, it, z, wj, delta, maxd
    p = cols(X)
    mx = mean(X)
    Xc = X :- mx
    G = cross(Xc, Xc)
    c = cross(Xc, y :- mean(y))
    w = J(p, 1, 0); Gw = J(p, 1, 0)
    for (it = 1; it <= 200000; it++) {
        maxd = 0
        for (j = 1; j <= p; j++) {
            z = 2 * (c[j] - Gw[j] + G[j, j] * w[j])
            wj = sign(z) * max((abs(z) - lam * a, 0)) / (2 * G[j, j] + lam * (1 - a))
            delta = wj - w[j]
            if (delta != 0) {
                Gw = Gw + G[., j] * delta
                w[j] = wj
                if (abs(delta) > maxd) maxd = abs(delta)
            }
        }
        if (maxd < 1e-11) break
    }
    return((mean(y) - mx * w) \ w)
}

load_p99()
a = st_numscalar("a_en")
lam = st_numscalar("l_en")
b = enet_cd(Y[pre, dn], Y[pre, tr], a, lam)
w = b[|2 \ rows(b)|]
gap = Y[., tr] - (b[1] :+ Y[., dn] * w)
// cross-validation: each donor in turn is the pseudo-treated unit
e = J(rows(dn), 1, 0)
for (k = 1; k <= rows(dn); k++) {
    oth = select(dn, dn :!= dn[k])
    bk = enet_cd(Y[pre, oth], Y[pre, dn[k]], a, lam)
    e[k] = mean((Y[post_, dn[k]] - (bk[1] :+ Y[post_, oth] * bk[|2 \ rows(bk)|])):^2)
}
post("enet", "alpha", a)
post("enet", "lambda", lam)
post("enet", "intercept", b[1])
post("enet", "att", mean(gap[post_]))
post("enet", "rmspe_pre", sqrt(mean(gap[pre]:^2)))
post("enet", "cv_error", mean(e))
post_w("enet", units[dn], w)
end
