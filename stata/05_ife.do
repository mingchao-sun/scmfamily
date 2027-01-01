* Interactive fixed effects / generalized SC (Xu 2017), one factor, no covariates: two-way
* effects and the factor from the donor states, California's loading from its pre-treatment years.
version 16
include scm_mata.do

mata:
load_p99()
C = Y[., dn]
mC = mean(vec(C))
xi = mean(C')' :- mC
R = C :- mean(C')' :- mean(C) :+ mC
svd(R', U = ., s = ., Vt = .)          // R has more columns than rows, so decompose R'
F = Vt'[., 1]
D = J(rows(pre), 1, 1), F[pre]
coef = qrsolve(D, Y[pre, tr] - xi[pre])
path = xi :+ coef[1] :+ F * coef[2]
gap = Y[., tr] - path
post("ife", "att", mean(gap[post_]))
post("ife", "rmspe_pre", sqrt(mean(gap[pre]:^2)))
end
