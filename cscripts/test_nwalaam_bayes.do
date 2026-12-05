* nwalaam method(bayes): the exchange algorithm against the exact posterior on a small network.
*   1. density only: the likelihood is binomial in the number of nodes with the outcome, so the posterior is known up to a one-dimensional
*      integral (computed by quadrature); the posterior mean and standard deviation of nwalaam agree within Monte Carlo error;
*   2. density and contagion on 12 nodes: the posterior by grid over the exactly enumerated likelihood (statistics by definition);
*   3. options, stored results, errors, a fit is reproducible with the same seed.
cscript
set seed 20261205
local nn = 12
mata:
mata set matastrict off
real matrix rand_graph(real scalar n, real scalar p)
{
	real matrix A
	A = runiform(n, n) :< p
	_diag(A, 0)
	A = uppertriangle(A, 0)
	A = A + A'
	return(A)
}
end
mata: A = rand_graph(`nn', 0.3); for (i = 1; i < `nn'; i++) A[i, i + 1] = A[i + 1, i] = 1
mata: E = selectindex(vec(A')); E = E[selectindex(floor((E :- 1) / `nn') :< mod(E :- 1, `nn'))]; st_local("ne", strofreal(rows(E)))
clear
set obs `ne'
generate from = .
generate to = .
mata: st_store(., "from", floor((E :- 1) / `nn') :+ 1); st_store(., "to", mod(E :- 1, `nn') :+ 1)
nwfromedge from to, undirected name(g12)
clear
set obs `nn'
set seed 5
generate y = (runiform() < 0.4)
// 1. density only
quietly count if y
local s = r(N)
mata:
s = `s'; n = `nn'; v = 100
th = rangen(-8, 8, 40001)
lp = s :* th :- n :* ln(1 :+ exp(th)) :- th:^2 / (2 * v)
w = exp(lp :- max(lp)); w = w / sum(w)
st_numscalar("pm", sum(w :* th))
st_numscalar("psd", sqrt(sum(w :* th:^2) - sum(w :* th)^2))
end
nwalaam y g12, effects(density) method(bayes) bayesiter(20000) bayesburn(2000) seed(11)
assert "`e(method)'" == "bayes"
matrix B = e(b)
matrix V = e(V)
matrix D = e(diag)
di "posterior mean: nwalaam " %8.4f B[1,1] " (mcse " %6.4f D[1,7] "), exact " %8.4f pm "   sd: nwalaam " %7.4f sqrt(V[1,1]) ", exact " %7.4f psd
assert abs(B[1,1] - pm) < 5 * D[1,7] + 0.02
assert abs(sqrt(V[1,1]) / psd - 1) < 0.1
di "PASS 1: density-only posterior equals the quadrature posterior"
// 2. density and contagion: the exact posterior over a grid
mata:
real rowvector zdef(real matrix A, real colvector y)
{
	real scalar i, j, c
	c = 0
	for (i = 1; i <= rows(A); i++) for (j = i + 1; j <= rows(A); j++) c = c + A[i,j] * y[i] * y[j]
	return((sum(y), c))
}
yo = st_data(., "y")
zobs = zdef(A, yo)
ns = 2^`nn'
Z = J(ns, 2, .)
for (k = 0; k < ns; k++) {
	yy = J(`nn', 1, 0)
	for (b = 1; b <= `nn'; b++) yy[b] = floor(k / 2^(b - 1)) - 2 * floor(k / 2^b)
	Z[k + 1, .] = zdef(A, yy)
}
g1 = rangen(-8, 4, 241); g2 = rangen(-4, 6, 241)
LP = J(241, 241, .)
for (i = 1; i <= 241; i++) for (j = 1; j <= 241; j++) {
	t = (g1[i], g2[j])
	lw = Z * t'
	LP[i, j] = zobs * t' - (max(lw) + ln(sum(exp(lw :- max(lw))))) - sum(t:^2) / 200
}
W = exp(LP :- max(LP)); W = W / sum(W)
m1 = sum(W :* g1); m2 = sum(W :* g2')
s1 = sqrt(sum(W :* g1:^2) - m1^2); s2 = sqrt(sum(W :* (g2'):^2) - m2^2)
st_matrix("pmean", (m1, m2)); st_matrix("psdev", (s1, s2))
end
nwalaam y g12, effects(density contagion) method(bayes) bayesiter(20000) bayesburn(3000) simsteps(3000) seed(21)
matrix B = e(b)
matrix V = e(V)
matrix D = e(diag)
forvalues j = 1/2 {
	di "effect `j': nwalaam mean " %8.4f B[1,`j'] " sd " %7.4f sqrt(V[`j',`j']) " (mcse " %6.4f D[`j',7] ")   exact mean " %8.4f pmean[1,`j'] " sd " %7.4f psdev[1,`j']
	assert abs(B[1,`j'] - pmean[1,`j']) < 5 * D[`j',7] + 0.03
	assert abs(sqrt(V[`j',`j']) / psdev[1,`j'] - 1) < 0.15
}
di "PASS 2: the posterior of density and contagion equals the exact posterior (grid over the enumerated likelihood)"
// 3. reproducible, stored results, display, predict after bayes
local m1 = B[1,1]
nwalaam y g12, effects(density contagion) method(bayes) bayesiter(20000) bayesburn(3000) simsteps(3000) seed(21)
assert reldif(e(b)[1,1], `m1') < 1e-12
assert e(acceptance) > 0.05 & e(acceptance) < 0.95
assert rowsof(e(draws)) == 20000
nwalaam, level(90)
predict double pb, pr
assert !missing(pb)
nwalaam y g12, effects(density contagion) method(bayes) bayesiter(2000) bayesburn(500) bayesthin(4) seed(3) priorvar(25)
assert rowsof(e(draws)) == 500
assert e(priorvar) == 25
di "PASS 3: reproducible with the same seed, stored results, display, thinning, predict"
// 4. errors
capture nwalaam y g12, effects(density) method(bayes) priorvar(0)
assert _rc == 198
capture nwalaam y g12, effects(density) method(bayes) bayesiter(10)
assert _rc == 198
di "test_nwalaam_bayes: ALL OK"
