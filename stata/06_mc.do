* Matrix completion (Athey et al. 2021): nuclear-norm penalised low rank matrix plus unit and year
* effects, California's post-treatment cells missing. Penalty = 0.1 x the value that sets L to zero.
version 16
include scm_mata.do

mata:
real scalar mc_obj(real matrix L, real colvector v, real rowvector u, real matrix M, real matrix O,
                   real scalar nobs, real scalar sing, real scalar lam)
{
    return(sum((((L :+ u :+ v) - M) :* O):^2) / nobs + lam * sing)
}

load_p99()
A = Y[., tr], Y[., dn]
O = J(rows(A), cols(A), 1)
O[post_, 1] = J(rows(post_), 1, 0)
M = A :* O
nobs = sum(O)
cu = colsum(O)
cv = rowsum(O)
L = J(rows(M), cols(M), 0)
u = J(1, cols(M), 0)
v = J(rows(M), 1, 0)
obj = mc_obj(L, v, u, M, O, nobs, 0, 0)
for (it = 1; it <= 1000; it++) {
    u = -colsum(((L :+ v) - M) :* O) :/ cu
    v = -rowsum(((L :+ u) - M) :* O) :/ cv
    cur = mc_obj(L, v, u, M, O, nobs, 0, 0)
    rel = (cur - obj) / obj
    if (rel < 1e-12 & rel >= 0) break
    obj = cur
}
E = (L :+ u) :+ v
G = (M - E) :* O
svd(G', U = ., s = ., Vt = .)
lam = 0.1 * 2 * max(s) / nobs
thr = lam * nobs / 2
obj = mc_obj(L, v, u, M, O, nobs, 0, lam)
for (it = 1; it <= 20000; it++) {
    u = -colsum(((L :+ v) - M) :* O) :/ cu
    v = -rowsum(((L :+ u) - M) :* O) :/ cv
    E = (L :+ u) :+ v
    Z = ((M - E) :* O) + L
    svd(Z', U = ., s = ., Vt = .)
    d = (s :- thr) :* ((s :- thr) :> 0)
    L = (U * diag(d) * Vt)'
    cur = mc_obj(L, v, u, M, O, nobs, sum(d), lam)
    rel = (obj - cur) / obj
    if (cur < 1e-8) break
    if (rel < 1e-12 & rel >= 0) break
    obj = cur
}
path = L[., 1] :+ u[1] :+ v
gap = Y[., tr] - path
post("mc", "att", mean(gap[post_]))
post("mc", "rmspe_pre", sqrt(mean(gap[pre]:^2)))
end
