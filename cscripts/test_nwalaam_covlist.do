cscript
* a covariate term of effects() takes a list of variables: ego(a b) is the model of ego(a) ego(b), same names, same order, same numbers
set seed 123
import delimited "dev/karate/karate_edges.csv", clear
nwfromedge from to, undirected name(karate)
clear
set obs 120
gen from = ceil(runiform() * 15)
gen to = ceil(runiform() * 15)
drop if from == to
nwfromedge from to, directed name(dnet)
import delimited "dev/karate/karate_nodes.csv", clear
gen double cc = age - 30
gen double cc2 = value - 5
gen str3 sname = "abc"
gen y2 = faction
local fast "method(ee) runs(2) iterations(3000) thin(50) burnin(500) seed(5)"


* one-mode undirected: every covariate term
foreach t in ego alter same diff samecontagion alterbinarytwostar1 samepartneractivity sameindirect {
	local lst "cc class"
	if substr("`t'", 1, 4) != "ego" & "`t'" != "alter" & "`t'" != "diff" local lst "senior gender"
	local one : word 1 of `lst'
	local two : word 2 of `lst'
	capture nwalaam y2 karate, effects(density contagion `t'(`one') `t'(`two')) `fast'
	local rc1 = _rc
	capture nwalaam y2 karate, effects(density contagion `t'(`lst')) `fast'
	local rc2 = _rc
	assert `rc1' == `rc2'
	if `rc1' == 0 {
		nwalaam y2 karate, effects(density contagion `t'(`one') `t'(`two')) `fast'
		matrix b1 = e(b)
		matrix V1 = e(V)
		local nm1 `: colnames e(b)'
		nwalaam y2 karate, effects(density contagion `t'(`lst')) `fast'
		assert "`: colnames e(b)'" == "`nm1'"
		assert "`e(effects)'" != ""
		assert mreldif(b1, e(b)) == 0
		assert mreldif(V1, e(V)) == 0
		assert colsof(e(b)) == 4
	}
	di as text "  PASS: `t'(`lst') as repeated, rc `rc1'"
}

* three variables, mixed with other terms, extra blanks
nwalaam y2 karate, effects(density contagion ego(cc class cc2) same(class)) `fast'
matrix bl = e(b)
local nml `: colnames e(b)'
nwalaam y2 karate, effects(density contagion ego(cc) ego(class) ego(cc2) same(class)) `fast'
assert "`: colnames e(b)'" == "`nml'"
assert mreldif(bl, e(b)) == 0
assert "`nml'" == "density contagion ego_cc ego_class ego_cc2 same_class"
nwalaam y2 karate, effects(density contagion ego(  cc    class  )) `fast'
assert "`: colnames e(b)'" == "density contagion ego_cc ego_class"
di as text "  PASS: three variables, blanks, mixed terms"

* errors name the term and the variable
capture noisily nwalaam y2 karate, effects(density ego(cc nosuchvar)) `fast'
assert _rc == 198
capture noisily nwalaam y2 karate, effects(density same(class sname)) `fast'
assert _rc == 198
capture noisily nwalaam y2 karate, effects(density ego(cc cc)) `fast'
assert _rc == 198
capture nwalaam y2 karate, effects(density ego(cc) ego(cc)) `fast'
assert _rc == 198
capture nwalaam y2 karate, effects(density contagion ego(cc) alter(cc cc2)) `fast'
assert _rc == 0
capture nwalaam y2 karate, effects(density ego()) `fast'
assert _rc == 198
capture nwalaam y2 karate, effects(density contagion(cc)) `fast'
assert _rc == 198
di as text "  PASS: errors"
* directed network
gen byte yd = runiform() < 0.45 in 1/15
keep in 1/15
foreach t in sendermatch receivermatch ego alter {
	capture nwalaam yd dnet, effects(density `t'(cc class)) method(ee) runs(2) iterations(3000) thin(50) burnin(500) seed(3)
	local rc2 = _rc
	capture nwalaam yd dnet, effects(density `t'(cc) `t'(class)) method(ee) runs(2) iterations(3000) thin(50) burnin(500) seed(3)
	assert _rc == `rc2'
}
di as text "  PASS: directed"

di as text "ALL OK test_nwalaam_covlist"
