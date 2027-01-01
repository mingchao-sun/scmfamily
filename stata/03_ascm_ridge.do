* Ridge augmented SC (Ben-Michael, Feller and Rothstein 2021), penalty chosen by leaving out one
* pre-treatment year at a time with the one-standard-error rule. Independent implementation in Mata.
version 16
include scm_mata.do

mata:
load_p99()
T0 = rows(pre)
// pre- and post-treatment outcomes centred on the donor mean of each year (donors in rows)
Xc = (Y[pre, dn] :- mean(Y[pre, dn]')')'
x1 = (Y[pre, tr] - mean(Y[pre, dn]')')'
sv = svdsv(Xc)
lmax = max(sv)^2
lambdas = lmax * ((1e-8)^(1/20)) :^ (0..20)
err = J(T0 - 1, cols(lambdas), 0)
for (i = 1; i <= T0 - 1; i++) {                 // augsynth holds out years 1 .. T0-1
    keep = selectindex((1..T0) :!= i)
    X0 = Xc[., keep]
    z1 = x1[keep]'
    syn = simplex_qp(2 * X0 * X0', -2 * X0 * z1)
    for (j = 1; j <= cols(lambdas); j++) {
        aug = syn + X0 * (luinv(cross(X0, X0) + lambdas[j] * I(cols(X0))) * (z1 - X0' * syn))
        err[i, j] = (x1[i] - Xc[., i]' * aug)^2
    }
}
m = mean(err)
se = sqrt(diagonal(variance(err))') / sqrt(rows(err))
jmin = selectindex(m :== min(m))[1]
lambda = max(select(lambdas, m :<= m[jmin] + se[jmin]))
syn = simplex_qp(2 * Xc * Xc', -2 * Xc * x1')
aug = syn + Xc * (luinv(cross(Xc, Xc) + lambda * I(T0)) * (x1' - Xc' * syn))
gap = Y[., tr] - Y[., dn] * aug
post("ascm_ridge", "att", mean(gap[post_]))
post("ascm_ridge", "lambda", lambda)
post_w("ascm_ridge", units[dn], aug)
end
