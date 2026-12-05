* nwalaam cutoff(): a valued network is used as the network of ties with value at least the cutoff.
*   fit with cutoff(c) equals the fit on the network dichotomised by hand (mple, exact), stored e(cutoff) is used by predict and simulate;
*   without cutoff(): a tie where the value is not 0 (as before).
set seed 20261206
local nn = 12
mata:
A = runiform(`nn', `nn'); A = A :* (runiform(`nn', `nn') :< .5); _diag(A, 0); A = uppertriangle(A, 0); A = A + A'
for (i = 1; i < `nn'; i++) A[i, i + 1] = A[i + 1, i] = 0.9
E = selectindex(vec(A')); E = E[selectindex(floor((E :- 1) / `nn') :< mod(E :- 1, `nn'))]
st_local("ne", strofreal(rows(E)))
end
clear
set obs `ne'
generate from = .
generate to = .
generate double w = .
mata: A2 = A; st_store(., "from", floor((E :- 1) / `nn') :+ 1); st_store(., "to", mod(E :- 1, `nn') :+ 1); st_store(., "w", vec(A')[E])
tempfile ed
save `ed'
nwfromedge from to w, undirected name(gv)
use `ed', clear
keep if w >= 0.5
nwfromedge from to, undirected name(gb)
clear
set obs `nn'
set seed 9
generate y = (runiform() < 0.45)
nwalaam y gv, effects(density contagion) method(exact) cutoff(0.5)
matrix B1 = e(b)
assert "`e(cutoff)'" == "0.5"
nwalaam y gb, effects(density contagion) method(exact)
matrix B2 = e(b)
assert mreldif(B1, B2) < 1e-10
// without cutoff: the valued network counts any non-zero value as a tie, which is a different network
nwalaam y gv, effects(density contagion) method(exact)
matrix B3 = e(b)
assert mreldif(B1, B3) > 1e-4
// predict and simulate use the stored cutoff
nwalaam y gv, effects(density contagion) mple cutoff(0.5)
predict double p1, pr
nwalaam y gb, effects(density contagion) mple
predict double p2, pr
assert abs(p1 - p2) < 1e-10
nwalaam y gv, effects(density contagion) mple cutoff(0.5)
nwalaam simulate, nsim(5) generate(sm) seed(3)
capture nwalaam y gv, effects(density) mple cutoff(abc)
assert _rc == 198
di "test_nwalaam_cutoff: ALL OK"
