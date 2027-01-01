* Shared helpers: data loading, a simplex-constrained QP solver, and result logging.
version 16
mata: mata clear
capture program drop load_p99
program define load_p99
    import delimited "../data/prop99_long.csv", clear varnames(1)
    encode state, gen(id)
    gen byte treated = (state == "California" & year >= 1989)
    xtset id year
end

mata:
mata set matastrict off

// projection of y onto {w >= 0, sum(w) = s}
real colvector proj_simplex(real colvector y, real scalar s)
{
    real colvector u, c
    real scalar n, k, theta
    n = rows(y)
    u = sort(y, -1)
    c = runningsum(u) :- s
    for (k = n; k >= 1; k--) if (u[k] - c[k] / k > 0) break
    theta = c[k] / k
    return((y :- theta) :* ((y :- theta) :> 0))
}

real scalar qval(real matrix H, real colvector g, real colvector w) return(0.5 * w' * H * w + g' * w)

// min 0.5 w'Hw + g'w  subject to w >= 0, sum(w) = 1
// accelerated projected gradient with restarts, then an exact solve on the support
real colvector simplex_qp(real matrix H, real colvector g)
{
    real colvector w, y, wn, S, sol, v
    real matrix K
    real scalar n, L, t, tn, it
    n = rows(g)
    H = (H + H') / 2
    L = max(symeigenvalues(H))
    if (L <= 0) L = 1
    w = J(n, 1, 1 / n); y = w; t = 1
    for (it = 1; it <= 400000; it++) {
        wn = proj_simplex(y - (H * y + g) / L, 1)
        if (max(abs(wn - w)) < 1e-14) { w = wn; break; }
        if ((y - wn)' * (wn - w) > 0) { t = 1; y = wn; }
        else {
            tn = (1 + sqrt(1 + 4 * t * t)) / 2
            y = wn + ((t - 1) / tn) * (wn - w)
            t = tn
        }
        w = wn
    }
    S = selectindex(w :> 1e-9)
    if (rows(S) < n | n == 1) {
        K = (H[S, S], J(rows(S), 1, 1)) \ (J(1, rows(S), 1), 0)
        sol = luinv(K) * ((-g[S]) \ 1)
        if (!hasmissing(sol)) {
            v = J(n, 1, 0); v[S] = sol[|1 \ rows(S)|]
            if (min(v) >= -1e-10 & qval(H, g, v) <= qval(H, g, w)) w = v
        }
    }
    return(w)
}

// append one number to the results file
void post(string scalar a, string scalar q, real scalar v)
{
    real scalar fh
    fh = fopen("results/stata_results.csv", "a")
    fput(fh, a + "," + q + "," + strofreal(v, "%21.12g"))
    fclose(fh)
    printf("%-12s %-22s %18.10f\n", a, q, v)
}

void post_w(string scalar a, string colvector units, real colvector w)
{
    real scalar i
    real scalar fh
    fh = fopen("results/stata_results.csv", "a")
    for (i = 1; i <= rows(w); i++) fput(fh, a + ",w:" + units[i] + "," + strofreal(w[i], "%21.12g"))
    fclose(fh)
}

// Prop 99 as a years x states matrix Y, state names, donor columns dn, treated column tr
void load_p99()
{
    external real matrix Y
    external string colvector units
    external real colvector dn, pre, post_, years
    external real scalar tr
    real scalar i, n
    stata("quietly load_p99")
    n = max(st_data(., "id"))
    units = J(n, 1, "")
    for (i = 1; i <= n; i++) units[i] = st_vlmap("id", i)
    stata("keep id year cigsale")
    stata("quietly reshape wide cigsale, i(year) j(id)")
    stata("sort year")
    years = st_data(., "year")
    Y = st_data(., "cigsale" :+ strofreal(1::n)')
    tr = selectindex(units :== "California")
    dn = selectindex(units :!= "California")
    pre = selectindex(years :< 1989)
    post_ = selectindex(years :>= 1989)
}
end
