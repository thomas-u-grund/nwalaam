*! version 1.5.2  10dec2026 _nwalaam_multi
* Copyright (C) 2026 Thomas U. Grund. Part of nwalaam; GNU GPL-3 (see LICENSE).
* nwalaam multi: several outcomes on the same network, fitted as ONE ALAAM on a stacked network (an ALAAM with several outcome nodes
* per actor, as noted by Stivala, Wang and Lomi 2024): R copies of the actors, the network repeated within each copy (shared effects),
* an own density for every outcome, optional outcome-specific effects, the co-occurrence of the outcomes of an actor (cooccur) and the
* contagion between the outcome of an actor and the other outcomes of its neighbours (crosscontagion).
capture program drop _nwalaam_multi
program _nwalaam_multi, eclass
	version 17
	syntax anything(name=args) , [EFFects(string) SPECific(string) CROSS(string) *]
	local __opts `"`options'"'
	local outs
	local netname
	local __rest `"`args'"'
	while `"`__rest'"' != "" {
		gettoken __w __rest : __rest
		capture confirm numeric variable `__w'
		if !_rc & "`netname'" == "" local outs `outs' `__w'
		else if "`netname'" == "" local netname `__w'
		else {
			di as error "nwalaam multi: unexpected word `__w'"
			error 198
		}
	}
	local R : word count `outs'
	if `R' < 2 {
		di as error "nwalaam multi needs at least two outcome variables: nwalaam multi y1 y2 [netname], effects(...)"
		error 198
	}
	if `"`effects'"' == "" & `"`specific'"' == "" & `"`cross'"' == "" {
		di as error "give effects() (one coefficient for all outcomes), specific() (one coefficient for each outcome) or cross()"
		error 198
	}
	local __e0 : list posof "density" in effects
	if `__e0' {
		di as error "density is estimated for each outcome automatically; do not list it in effects()"
		error 198
	}
	foreach c of local cross {
		if !inlist("`c'", "cooccur", "crosscontagion") {
			di as error "cross() takes cooccur and crosscontagion"
			error 198
		}
	}
	foreach c of local specific {
		if !inlist("`c'", "contagion", "activity", "twostar", "threestar") & substr("`c'", 1, 4) != "ego(" {
			di as error "specific() takes contagion, activity, twostar, threestar and ego(varname); put other effects in effects() (one coefficient for all outcomes)"
			error 198
		}
	}
	local netname = trim("`netname'")
	_nwsyntax `netname', max(1)
	if "`is2mode'" == "true" | "`directed'" == "true" {
		di as error "nwalaam multi works with undirected one-mode networks"
		error 198
	}
	mata: __nwm_A = *(`netobj'->get_matrix())
	mata: __nwm_A = (editmissing(__nwm_A, 0) :!= 0); _diag(__nwm_A, 0); __nwm_A = (__nwm_A :| __nwm_A') :+ 0
	mata: st_local("__n", strofreal(rows(__nwm_A)))
	if `__n' != _N {
		capture mata: mata drop __nwm_*
		di as error "{p 0 0 2}the dataset has `=_N' observations but the network has `__n' actors: nwalaam multi needs one row per actor, in the order of the network.{p_end}"
		error 198
	}
	local N = `R' * `__n'
	unab __allv : _all
	local __numv
	foreach v of local __allv {
		capture confirm numeric variable `v'
		if !_rc local __numv `__numv' `v'
	}
	local __nv : word count `__numv'
	// everything is read from the dataset while it is current
	mata: __nwm_Y = st_data(., tokens("`outs'"))
	mata: __nwm_V = st_data(., tokens("`__numv'"))
	mata: __nwm_I = I(`R'); __nwm_O = J(`R', `R', 1) - I(`R')
	mata: __nwm_deg = rowsum(__nwm_A)
	capture frame drop __nwm_stack
	frame create __nwm_stack
	frame __nwm_stack {
		quietly set obs `N'
		quietly gen double __y = .
		mata: st_store(., "__y", vec(__nwm_Y))
		local __j 0
		foreach v of local __numv {
			local ++__j
			quietly gen double `v' = .
			mata: st_store(., "`v'", J(`R', 1, 1) # __nwm_V[., `__j'])
		}
	}
	// networks: the stacked network (shared effects), the same-actor links, the cross links, one block network per outcome
	local __nets
	local __k 0
	local __E_spec
	local __N_spec
	local __E_dens
	local __N_dens
	foreach o of local outs {
		local ++__k
		frame __nwm_stack {
			quietly gen double __d_`__k' = 0
			mata: st_store(., "__d_`__k'", vec((__nwm_I[., `__k'] # J(`__n', 1, 1))))
		}
		local __E_dens `__E_dens' ego(__d_`__k')
		local __N_dens `__N_dens' density:`o'
	}
	foreach c of local specific {
		local __k 0
		foreach o of local outs {
			local ++__k
			if "`c'" == "contagion" {
				local __E_spec `__E_spec' settinghomophily(__nwm_blk`__k')
			}
			else if "`c'" == "activity" | "`c'" == "twostar" | "`c'" == "threestar" {
				frame __nwm_stack {
					capture confirm variable __s_`c'_`__k'
					if _rc {
						quietly gen double __s_`c'_`__k' = 0
						if "`c'" == "activity" mata: st_store(., "__s_`c'_`__k'", vec((__nwm_I[., `__k'] # __nwm_deg)))
						if "`c'" == "twostar" mata: st_store(., "__s_`c'_`__k'", vec((__nwm_I[., `__k'] # (__nwm_deg :* (__nwm_deg :- 1) :/ 2))))
						if "`c'" == "threestar" mata: st_store(., "__s_`c'_`__k'", vec((__nwm_I[., `__k'] # (__nwm_deg :* (__nwm_deg :- 1) :* (__nwm_deg :- 2) :/ 6))))
					}
				}
				local __E_spec `__E_spec' ego(__s_`c'_`__k')
			}
			else {
				// ego(varname): the covariate of the outcome's own copy
				local __vv = substr("`c'", 5, length("`c'") - 5)
				frame __nwm_stack {
					capture confirm variable __s_ego_`__vv'_`__k'
					if _rc {
						quietly gen double __s_ego_`__vv'_`__k' = `__vv' * __d_`__k'
					}
				}
				local __E_spec `__E_spec' ego(__s_ego_`__vv'_`__k')
			}
			local __N_spec `__N_spec' `c':`o'
		}
	}
	local __E_cross
	local __N_cross
	foreach c of local cross {
		if "`c'" == "cooccur" local __E_cross `__E_cross' settinghomophily(__nwm_same)
		else local __E_cross `__E_cross' settinghomophily(__nwm_cross)
		local __N_cross `__N_cross' `c'
	}
	// build the networks (matrix variables) and declare them
	capture nwdrop __nwm_main __nwm_same __nwm_cross
	forvalues k = 1/`R' {
		capture nwdrop __nwm_blk`k'
	}
	local __mk "main same cross"
	mata: __nwm_M = __nwm_I # __nwm_A; __nwm_S = __nwm_O # I(`__n'); __nwm_X = __nwm_O # __nwm_A
	forvalues k = 1/`R' {
		mata: __nwm_B`k' = (__nwm_I[., `k'] * __nwm_I[`k', .]) # __nwm_A
	}
	local __todo "M main"
	if `: list posof "cooccur" in cross' local __todo `__todo' S same
	if `: list posof "crosscontagion" in cross' local __todo `__todo' X cross
	local __todo2 `__todo'
	while `"`__todo2'"' != "" {
		gettoken __m __todo2 : __todo2
		gettoken __nm __todo2 : __todo2
		_nwalaam_multi_net `__m' `__nm' `N'
	}
	if `: list posof "contagion" in specific' {
		forvalues k = 1/`R' {
			_nwalaam_multi_net B`k' blk`k' `N'
		}
	}
	local __eff `__E_shared' `__E_spec' `__E_dens' `__E_cross'
	local __eff `effects' `__E_spec' `__E_dens' `__E_cross'
	local __nms `effects' `__N_spec' `__N_dens' `__N_cross'
	capture noisily quietly frame __nwm_stack: nwalaam __y __nwm_main, effects(`__eff') `__opts'
	local __rc = _rc
	capture mata: mata drop __nwm_*
	foreach __x in main same cross {
		capture nwdrop __nwm_`__x'
	}
	forvalues k = 1/`R' {
		capture nwdrop __nwm_blk`k'
	}
	capture frame drop __nwm_stack
	if `__rc' exit `__rc'
	// names, markers
	tempname b V
	matrix `b' = e(b)
	matrix `V' = e(V)
	local __p : word count `__nms'
	if colsof(`b') == `__p' {
		matrix colnames `b' = `__nms'
		matrix rownames `V' = `__nms'
		matrix colnames `V' = `__nms'
		ereturn repost b = `b' V = `V', rename
	}
	ereturn local multi "multi"
	ereturn local depvar "`outs'"
	ereturn local network "`netname'"
	ereturn local outcomes "`outs'"
	ereturn scalar nout = `R'
	ereturn local title "Multivariate autologistic actor attribute model (`e(method)'); outcomes: `outs'"
	nwalaam
end

* declares the N x N 0/1 matrix __nwm_<mat> as the undirected network __nwm_<name> (in a frame of its own, so that nwset cannot touch the stacked data)
capture program drop _nwalaam_multi_net
program _nwalaam_multi_net
	args mat name N
	capture frame drop __nwm_tmp
	frame create __nwm_tmp
	frame __nwm_tmp {
		quietly set obs `N'
		forvalues j = 1/`N' {
			quietly gen double __v`j' = .
		}
		forvalues j = 1/`N' {
			mata: st_store(., "__v`j'", __nwm_`mat'[., `j'])
		}
		quietly nwset __v*, name(__nwm_`name') undirected nooutput replace
	}
	frame drop __nwm_tmp
end
