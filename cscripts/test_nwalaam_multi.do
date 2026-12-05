* nwalaam multi: two outcomes on one network, fitted as one ALAAM on a stacked network, against an independent enumeration.
*   n = 5 actors, 2 outcomes: 2^10 states. Statistics by definition: density of each outcome, contagion shared over the outcomes and
*   outcome-specific, co-occurrence of the two outcomes of an actor, cross-contagion (outcome 1 of i, outcome 2 of a tie partner j).
set seed 20261207
local n = 7
mata:
mata set matastrict off
A = (0,1,1,0,0,0,1 \ 1,0,1,1,0,0,0 \ 1,1,0,0,1,0,0 \ 0,1,0,0,1,1,0 \ 0,0,1,1,0,1,0 \ 0,0,0,1,1,0,1 \ 1,0,0,0,0,1,0)
real rowvector zmulti(real matrix A, real colvector y1, real colvector y2)
{
	real scalar i, j, c1, c2, co, cx
	c1 = 0; c2 = 0; cx = 0
	for (i = 1; i <= rows(A); i++) for (j = i + 1; j <= rows(A); j++) {
		c1 = c1 + A[i,j] * y1[i] * y1[j]
		c2 = c2 + A[i,j] * y2[i] * y2[j]
	}
	for (i = 1; i <= rows(A); i++) for (j = 1; j <= rows(A); j++) cx = cx + A[i,j] * y1[i] * y2[j]
	co = sum(y1 :* y2)
	// density1, density2, contagion1, contagion2, cooccur, crosscontagion
	return((sum(y1), sum(y2), c1, c2, co, cx))
}
ns = 2^14
Z = J(ns, 6, .)
for (s = 0; s < ns; s++) {
	b = J(14, 1, 0)
	for (k = 1; k <= 14; k++) b[k] = floor(s / 2^(k - 1)) - 2 * floor(s / 2^k)
	Z[s + 1, .] = zmulti(A, b[1..7], b[8..14])
}
// one outcome pair drawn from the model at known coefficients
th0 = (-0.6, -0.8, 0.5, 0.3, 0.4, 0.2)
lw = Z * th0'
pr = exp(lw :- max(lw)); pr = pr / sum(pr)
idx = selectindex(runningsum(pr) :>= runiform(1, 1))[1]
s = idx - 1
bo = J(14, 1, 0)
for (k = 1; k <= 14; k++) bo[k] = floor(s / 2^(k - 1)) - 2 * floor(s / 2^k)
zobs = Z[idx, .]
th = J(1, 6, 0)
for (it = 1; it <= 300; it++) {
	lw = Z * th'
	pr = exp(lw :- max(lw)); pr = pr / sum(pr)
	Ez = pr' * Z
	Cz = cross(Z, pr, Z) - Ez' * Ez
	step = invsym(Cz) * (zobs - Ez)'
	step = step * min((1, 1 / max(abs(step))))
	th = th + step'
	if (max(abs(step)) < 1e-10) break
}
st_matrix("ref", th)
st_matrix("refse", sqrt(diagonal(invsym(Cz)))')
st_matrix("A", A)
st_matrix("bo", bo')
end
clear
set obs 7
forvalues j = 1/7 {
	generate double v`j' = .
}
mata: st_store(., ("v1","v2","v3","v4","v5","v6","v7"), A)
nwset v1 v2 v3 v4 v5 v6 v7, name(g7) undirected
drop v1-v7
generate byte ya = .
generate byte yb = .
mata: st_store(., "ya", bo[|1 \ 7|]); st_store(., "yb", bo[|8 \ 14|])
matrix list ref
assert max(abs(ref[1,1]), abs(ref[1,2]), abs(ref[1,3]), abs(ref[1,4]), abs(ref[1,5]), abs(ref[1,6])) < 8
// the exact fit of nwalaam multi: shared contagion is NOT in the reference, so use outcome-specific contagion
nwalaam multi ya yb g7, specific(contagion) cross(cooccur crosscontagion) method(exact)
matrix B = e(b)
matrix SE = vecdiag(e(V))
local nm : colnames B
di "names: `nm'"
// order in nwalaam: specific contagion (y1, y2), density (y1, y2), cooccur, crosscontagion; reference: dens1 dens2 cont1 cont2 cooccur cross
matrix R2 = (ref[1,3], ref[1,4], ref[1,1], ref[1,2], ref[1,5], ref[1,6])
matrix S2 = (refse[1,3], refse[1,4], refse[1,1], refse[1,2], refse[1,5], refse[1,6])
forvalues j = 1/6 {
	assert abs(B[1, `j'] - R2[1, `j']) < 1e-5
	assert abs(sqrt(SE[1, `j']) - S2[1, `j']) < 1e-5
}
assert "`e(multi)'" == "multi"
assert e(nout) == 2
assert e(N) == 14
di "PASS 1: nwalaam multi (exact) equals the independent enumeration of the bivariate model"
// 2. shared contagion: one coefficient for both outcomes: reference with the summed contagion statistic
mata:
Z2 = (Z[., 1], Z[., 2], Z[., 3] + Z[., 4], Z[., 5], Z[., 6])
z2 = (zobs[1], zobs[2], zobs[3] + zobs[4], zobs[5], zobs[6])
th2 = J(1, 5, 0)
for (it = 1; it <= 300; it++) {
	lw = Z2 * th2'
	pr = exp(lw :- max(lw)); pr = pr / sum(pr)
	Ez = pr' * Z2
	Cz = cross(Z2, pr, Z2) - Ez' * Ez
	step = invsym(Cz) * (z2 - Ez)'
	step = step * min((1, 1 / max(abs(step))))
	th2 = th2 + step'
	if (max(abs(step)) < 1e-10) break
}
st_matrix("ref2", th2)
end
nwalaam multi ya yb g7, effects(contagion) cross(cooccur crosscontagion) method(exact)
matrix B = e(b)
// order: contagion, density y1, density y2, cooccur, crosscontagion; reference: dens1 dens2 cont cooccur cross
matrix R3 = (ref2[1,3], ref2[1,1], ref2[1,2], ref2[1,4], ref2[1,5])
forvalues j = 1/5 {
	assert abs(B[1, `j'] - R3[1, `j']) < 1e-5
}
di "PASS 2: shared contagion"
// 3. errors and the stored names
capture nwalaam multi ya g7, effects(contagion)
assert _rc == 198
capture nwalaam multi ya yb g7, effects(density)
assert _rc == 198
capture nwalaam multi ya yb g7, specific(sender)
assert _rc == 198
estat ic
// 4. the other methods run; post-estimation that needs the stacked data refuses
nwalaam multi ya yb g7, effects(contagion) cross(cooccur) method(bayes) bayesiter(500) bayesburn(300) seed(5)
assert "`e(method)'" == "bayes"
nwalaam multi ya yb g7, effects(contagion) cross(cooccur) seed(5)
assert "`e(method)'" == "sa"
capture predict double pm, pr
assert _rc == 198
capture nwalaam simulate, nsim(2) generate(zz)
assert _rc == 198
capture estat gof
assert _rc == 198
di "PASS 4: sa and bayes run, unavailable post-estimation is refused"
di "test_nwalaam_multi: ALL OK"
