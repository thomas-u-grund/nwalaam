*! version 1.5.0  06dec2026 nwalaam_p
* Copyright (C) 2026 Thomas U. Grund. Part of nwalaam; GNU GPL-3 (see LICENSE).
* predict after nwalaam: the probability (pr, default) or the log odds (xb) that an actor has the outcome 1, given the outcomes of all other actors
capture program drop nwalaam_p
program nwalaam_p
	version 14
	syntax newvarname [if] [in] [, PR XB]
	if "`e(cmd)'" != "nwalaam" error 301
	if "`e(multi)'" != "" {
		di as error "{p 0 0 2}this is not available after {bf:nwalaam multi}: the model was fitted on a stacked network that is not kept. Refit each outcome with {bf:nwalaam} for simulation, goodness of fit, bootstrap or predictions.{p_end}"
		exit 198
	}
	if "`e(multi)'" != "" {
		di as error "{p 0 0 2}this is not available after {bf:nwalaam multi}: the model was fitted on a stacked network that is not kept. Refit each outcome with {bf:nwalaam} for simulation, goodness of fit, bootstrap or predictions.{p_end}"
		exit 198
	}
	if "`pr'" != "" & "`xb'" != "" {
		di as error "only one of pr and xb is allowed"
		exit 198
	}
	if "`xb'" == "" local pr pr
	_nwalaam_libcheck
	marksample touse, novarlist
	local depvar `"`e(depvar)'"'
	local netname `"`e(network)'"'
	local effects `"`e(effects_spec)'"'
	local mode = cond("`e(modeopt)'" == "", "1", "`e(modeopt)'")
	local zone `"`e(zone)'"'
	local sampler `"`e(samplerarg)'"'
	tempname TH
	matrix `TH' = e(b)
	_nwalaam_prep `depvar' `netname', effects(`effects') mode(`mode') zone(`zone') sampler(`sampler') cutoff(`e(cutoff)')
	local __P : word count `__names'
	if colsof(`TH') != `__P' {
		capture mata: mata drop __nwalaam_*
		di as error "the model has `=colsof(`TH')' coefficients but the effects give `__P'"
		exit 503
	}
	tempvar __v
	quietly gen double `__v' = .
	capture noisily mata: st_store(__nwalaam_rows, "`__v'", AlaamLinPred(__nwalaam_adj, `__dir', __nwalaam_y, __nwalaam_et, __nwalaam_ep, __nwalaam_ec, __nwalaam_cov, st_matrix("`TH'")))
	local __rc = _rc
	capture mata: mata drop __nwalaam_*
	if `__rc' exit `__rc'
	if "`xb'" != "" {
		quietly gen `typlist' `varlist' = `__v' if `touse'
		label variable `varlist' "Linear prediction (log odds of the outcome given all other actors)"
	}
	else {
		quietly gen `typlist' `varlist' = invlogit(`__v') if `touse'
		label variable `varlist' "Pr(outcome = 1 | all other actors), nwalaam"
	}
end
