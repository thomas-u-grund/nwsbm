*! version 1.3.1  08dec2026 nwsbm_estat
* Copyright (C) 2026 Thomas U. Grund. Part of nwsbm; GNU GPL-3 (see LICENSE).
capture program drop nwsbm_estat
program nwsbm_estat, rclass
	version 14
	if "`e(cmd)'" != "nwsbm" error 301
	gettoken sub rest : 0, parse(" ,")
	local len = length("`sub'")
	if "`e(groups)'" != "" {
		if "`sub'" == "icl" | ("`sub'" != "" & `len' >= 3 & "`sub'" == substr("icl", 1, `len')) {
			di
			di as text "Model selection by the integrated classification likelihood, multipartite model, groups: " as result "`e(groups)'"
			matrix list e(ICLtable), noheader format(%11.3f)
			return add
		}
		else if "`sub'" == "blocks" | ("`sub'" != "" & `len' >= 2 & "`sub'" == substr("blocks", 1, `len')) {
			forvalues k = 1/`=e(K)' {
				di as text "Block sizes of group `: word `k' of `e(groups)'':"
				matrix list e(blocksize`k'), noheader format(%9.0f)
			}
		}
		else {
			di as error "estat `sub' is not available after a multipartite fit; use {bf:estat icl} or {bf:estat blocks}"
			exit 198
		}
		exit
	}
	if "`e(dependent)'" == "yes" & "`sub'" != "icl" & !("`sub'" != "" & `len' >= 2 & "`sub'" == substr("blocks", 1, `len')) {
		di as error "estat `sub' is not available after a dependent multiplex fit (the layers are not independent given the blocks); the parameters are in e(pi1), e(pi2), ... and e(Sigma) or e(pi00) ... e(pi11), the memberships in generate()"
		exit 198
	}
	if (e(npc) < . | e(npc2) < .) & ("`sub'" == "gof" | ("`sub'" != "" & `len' >= 3 & "`sub'" == substr("simulate", 1, `len')) | ("`sub'" != "" & `len' >= 4 & "`sub'" == substr("bootstrap", 1, `len'))) {
		di as error "estat `sub' is not available after a fit with node covariates of the memberships (the simulation and the refits would need the covariates); estat icl, blocks and fitted are available"
		exit 198
	}
	if "`sub'" == "icl" | ("`sub'" != "" & `len' >= 3 & "`sub'" == substr("icl", 1, `len')) {
		_nwsbm_estat_icl `rest'
		return add
	}
	else if "`sub'" == "blocks" | ("`sub'" != "" & `len' >= 2 & "`sub'" == substr("blocks", 1, `len')) {
		_nwsbm_estat_blocks `rest'
		return add
	}
	else if "`sub'" == "fitted" | ("`sub'" != "" & `len' >= 3 & "`sub'" == substr("fitted", 1, `len')) {
		_nwsbm_estat_fitted `rest'
		return add
	}
	else if "`sub'" == "simulate" | ("`sub'" != "" & `len' >= 3 & "`sub'" == substr("simulate", 1, `len')) {
		_nwsbm_estat_simulate `rest'
		return add
	}
	else if "`sub'" == "bootstrap" | ("`sub'" != "" & `len' >= 4 & "`sub'" == substr("bootstrap", 1, `len')) {
		_nwsbm_estat_boot `rest'
		return add
	}
	else if "`sub'" == "gof" {
		_nwsbm_estat_gof `rest'
		return add
	}
	else {
		di as error "estat `sub' is not available after nwsbm; use {bf:estat icl}, {bf:estat blocks}, {bf:estat fitted}, {bf:estat simulate}, {bf:estat gof} or {bf:estat bootstrap}"
		error 198
	}
end

capture program drop _nwsbm_estat_icl
program _nwsbm_estat_icl, rclass
	syntax [, noHEader]
	tempname T
	matrix `T' = e(ICLtable)
	local two = ("`e(membership)'" == "LBM")
	local c0 = cond(`two', 3, 2)
	local ncol = colsof(`T')
	di
	di as text "Model selection by the integrated classification likelihood, `e(model)' model"
	di as text "{hline 13}{c TT}{hline 14}{hline 12}{hline 12}{hline 12}{hline 12}"
	di as text %12s "Blocks" " {c |}" %13s "ICL" %12s "J" %12s "PL" %12s "H" %12s "parameters"
	di as text "{hline 13}{c +}{hline 14}{hline 12}{hline 12}{hline 12}{hline 12}"
	* the starred row is the fit's own selection (e(Q), e(Q2)); the fit takes the first row of the table whose ICL is within 1e-9 of the largest,
	* i.e. on ties the smallest number of blocks (one-mode) or the smallest Q1 and then the smallest Q2 (two-mode)
	local bi = .
	forvalues r = 1/`=rowsof(`T')' {
		if `T'[`r', 1] == e(Q) & (`two' == 0 | `T'[`r', 2] == e(Q2)) local bi = `r'
	}
	forvalues r = 1/`=rowsof(`T')' {
		local mark = cond(`r' == `bi', "*", " ")
		local lab = cond(`two', string(`T'[`r', 1]) + " x " + string(`T'[`r', 2]), string(`T'[`r', 1]))
		di as text %11s "`lab'" "`mark' {c |}" as result %13.2f `T'[`r', `c0'] %12.2f `T'[`r', `c0' + 1] %12.2f `T'[`r', `c0' + 2] %12.2f `T'[`r', `c0' + 3] %12.0f `T'[`r', `c0' + 4]
	}
	di as text "{hline 13}{c BT}{hline 14}{hline 12}{hline 12}{hline 12}{hline 12}"
	di as text "* selected by the largest ICL (ties within 1e-9: fewest blocks)"
	return matrix table = `T'
end

capture program drop _nwsbm_estat_blocks
program _nwsbm_estat_blocks, rclass
	syntax [, noHEader]
	if e(layers) < . {
		di as error "estat blocks is not available after a multiplex fit; the block parameters of the layers are in e(pi1), e(pi2), ..."
		exit 198
	}
	tempname PI SZ AL S
	local two = ("`e(membership)'" == "LBM")
	matrix `PI' = e(pi)
	matrix `SZ' = e(blocksize)
	matrix `AL' = e(alpha)
	local q = colsof(`SZ')
	local what = cond("`e(model)'" == "bernoulli", "within", cond("`e(model)'" == "poisson", "within", "within"))
	di
	if `two' di as text "Blocks of mode 1 (rows of the connectivity matrix)"
	else di as text "Blocks"
	di as text "{hline 8}{c TT}{hline 36}"
	di as text %7s "Block" " {c |}" %10s "Size" %12s "Proportion" %14s cond(`two', "Mean tie", "Within")
	di as text "{hline 8}{c +}{hline 36}"
	matrix `S' = J(`q', 3, .)
	forvalues k = 1/`q' {
		local w = .
		if `two' {
			local s = 0
			forvalues l = 1/`=colsof(`PI')' {
				local s = `s' + `PI'[`k', `l'] * e(alpha2)[1, `l']
			}
			local w = `s'
		}
		else local w = `PI'[`k', `k']
		matrix `S'[`k', 1] = `SZ'[1, `k']
		matrix `S'[`k', 2] = `AL'[1, `k']
		matrix `S'[`k', 3] = `w'
		di as text %7.0f `k' " {c |}" as result %10.0f `SZ'[1, `k'] %12.4f `AL'[1, `k'] %14.4f `w'
	}
	di as text "{hline 8}{c BT}{hline 36}"
	matrix colnames `S' = size proportion connectivity
	return matrix blocks = `S'
	if `two' {
		tempname SZ2 AL2 S2
		matrix `SZ2' = e(blocksize2)
		matrix `AL2' = e(alpha2)
		local q2 = colsof(`SZ2')
		matrix `S2' = J(`q2', 3, .)
		di
		di as text "Blocks of mode 2 (columns of the connectivity matrix)"
		di as text "{hline 8}{c TT}{hline 36}"
		di as text %7s "Block" " {c |}" %10s "Size" %12s "Proportion" %14s "Mean tie"
		di as text "{hline 8}{c +}{hline 36}"
		forvalues l = 1/`q2' {
			local s = 0
			forvalues k = 1/`q' {
				local s = `s' + `PI'[`k', `l'] * `AL'[1, `k']
			}
			matrix `S2'[`l', 1] = `SZ2'[1, `l']
			matrix `S2'[`l', 2] = `AL2'[1, `l']
			matrix `S2'[`l', 3] = `s'
			di as text %7.0f `l' " {c |}" as result %10.0f `SZ2'[1, `l'] %12.4f `AL2'[1, `l'] %14.4f `s'
		}
		di as text "{hline 8}{c BT}{hline 36}"
		matrix colnames `S2' = size proportion connectivity
		return matrix blocks2 = `S2'
	}
	else {
		di as text "Within: connectivity within the block (the diagonal of the connectivity matrix)."
	}
end

* ---- fitted values, simulation and goodness of fit (one-mode networks without covariates and without degree correction) ----
capture program drop _nwsbm_chk
program _nwsbm_chk
	args what
	if e(layers) < . | e(waves) < . {
		di as error "estat `what' is available for one-network fits; after a multiplex or dynamic fit use {bf:estat fitted}, {bf:estat simulate} and {bf:estat gof}"
		exit 198
	}
	if "`e(membership)'" == "LBM" {
		di as error "estat `what' is available for one-mode networks"
		exit 198
	}
	if e(ncov) > 0 {
		capture mata: mata describe __nwsbm_xk
		if _rc {
			di as error "the covariates of the fit are no longer available; refit before estat `what'"
			exit 498
		}
	}
	capture mata: mata describe __nwsbm_tau
	if _rc {
		di as error "the memberships of the fit are no longer available; refit before estat `what'"
		exit 498
	}
end


* a network of nwcommands from the Mata matrix __nwsbm_out
capture program drop _nwsbm_mknet
program _nwsbm_mknet
	syntax name(name=nm), [valued replace]
	local n = e(N)
	local dir = cond(e(directed), "directed", "undirected")
	capture _nwsyntax `nm', max(1)
	local exists = (_rc == 0)
	if `exists' & "`replace'" == "" {
		di as error "{p 0 0 2}network {bf:`nm'} exists already; use another name or the replace option.{p_end}"
		exit 110
	}
	if `exists' nwdrop `nm'
	preserve
	clear
	quietly set obs `n'
	forvalues j = 1/`n' {
		quietly gen double __sbmo`j' = .
	}
	mata: st_store(., ., __nwsbm_out)
	nwset __sbmo*, name(`nm') `dir' `valued'
	restore
end

capture program drop _nwsbm_estat_fitted
program _nwsbm_estat_fitted, rclass
	version 14
	syntax , GENerate(string) [REPLACE]
	if e(layers) < . | e(waves) < . {
		_nwsbm_multi_fitted `generate', `replace'
		exit
	}
	_nwsbm_chk fitted
	_nwsbm_cxprep
	local cx = r(cx)
	capture mata: mata drop __nwsbm_out
	if `cx' mata: __nwsbm_out = SbmFitted2()
	else mata: __nwsbm_out = SbmFitted()
	_nwsbm_mknet `generate', valued `replace'
	mata: st_numscalar("__nwsbm_mp", sum(__nwsbm_out) / (rows(__nwsbm_out) * (rows(__nwsbm_out) - 1)))
	return scalar mean = scalar(__nwsbm_mp)
	scalar drop __nwsbm_mp
	capture mata: mata drop __nwsbm_out
	di as text "Expected tie values of the fitted `e(model)' model (membership probabilities times block parameters) stored as the valued network {bf:`generate'}."
end

capture program drop _nwsbm_estat_simulate
program _nwsbm_estat_simulate, rclass
	version 14
	syntax , GENerate(string) [NSIM(integer 1) SEED(integer -1) MAPmembers REPLACE]
	if e(layers) < . | e(waves) < . {
		_nwsbm_multi_simulate `generate', nsim(`nsim') seed(`seed') `mapmembers' `replace'
		exit
	}
	_nwsbm_chk simulate
	_nwsbm_cxprep
	local cx = r(cx)
	if `nsim' < 1 | `nsim' > 10000 {
		di as error "nsim() must be between 1 and 10000"
		exit 198
	}
	if `seed' >= 0 set seed `seed'
	local model = cond("`e(model)'" == "bernoulli", 0, cond("`e(model)'" == "poisson", 1, cond("`e(model)'" == "gaussian", 2, cond("`e(model)'" == "zipoisson", 3, 4))))
	local bvar = ("`e(blockvar)'" == "yes")
	local um = ("`mapmembers'" != "")
	local valued = cond(`model' == 0, "", "valued")
	if `cx' & "`e(model)'" == "bernoulli" local valued ""
	forvalues s = 1/`nsim' {
		local nm = cond(`nsim' == 1, "`generate'", "`generate'_`s'")
		capture mata: mata drop __nwsbm_out
		if `cx' mata: __nwsbm_out = SbmSimulate2(`um')
		else mata: __nwsbm_out = SbmSimulate(`=e(directed)', `model', `um', `bvar')
		_nwsbm_mknet `nm', `valued' `replace'
	}
	capture mata: mata drop __nwsbm_out
	return scalar nsim = `nsim'
	di as text "`nsim' network(s) drawn from the fitted `e(model)' model (" cond(`um', "blocks fixed at the most probable ones", "blocks drawn from the estimated proportions") ") stored as {bf:" cond(`nsim' == 1, "`generate'", "`generate'_1 ... `generate'_`nsim'") "}."
end

capture program drop _nwsbm_estat_gof
program _nwsbm_estat_gof, rclass
	version 14
	syntax [, NSIM(integer 100) SEED(integer -1) MAPmembers PPC]
	if e(layers) < . | e(waves) < . {
		_nwsbm_multi_gof, nsim(`nsim') seed(`seed') `mapmembers' `ppc'
		return add
		exit
	}
	if "`ppc'" != "" _nwsbm_chk ppc
	else _nwsbm_chk gof
	_nwsbm_cxprep
	local cx = r(cx)
	if "`ppc'" != "" {
		if "`mapmembers'" != "" {
			di as error "ppc and mapmembers cannot be combined"
			exit 198
		}
		_nwsbm_estat_ppc, nsim(`nsim') seed(`seed')
		return add
		exit
	}
	if `nsim' < 10 | `nsim' > 10000 {
		di as error "nsim() must be between 10 and 10000"
		exit 198
	}
	if `seed' >= 0 set seed `seed'
	local netname "`e(network)'"
	_nwsyntax `netname', max(1)
	local dir = e(directed)
	local model = cond("`e(model)'" == "bernoulli", 0, cond("`e(model)'" == "poisson", 1, cond("`e(model)'" == "gaussian", 2, cond("`e(model)'" == "zipoisson", 3, 4))))
	local bvar = ("`e(blockvar)'" == "yes")
	local um = ("`mapmembers'" != "")
	capture mata: mata drop __nwsbm_yo __nwsbm_sim
	mata: __nwsbm_yo = sbm_ymat(*(`netobj'->get_matrix()), `dir')
	mata: st_local("miss", strofreal(sum(__nwsbm_yo :>= .)))
	if `miss' > 0 {
		capture mata: mata drop __nwsbm_yo
		di as error "estat gof does not handle a network with missing ties"
		exit 198
	}
	tempname OBS SIM
	mata: st_matrix("`OBS'", SbmStats(__nwsbm_yo, `dir'))
	mata: __nwsbm_sim = J(`nsim', 7, .); for (__k = 1; __k <= `nsim'; __k++) __nwsbm_sim[__k, .] = SbmStats(`=cond(`cx', "SbmSimulate2(`um')", "SbmSimulate(`dir', `model', `um', `bvar')")', `dir')
	mata: st_matrix("`SIM'", __nwsbm_sim)
	capture mata: mata drop __nwsbm_yo __nwsbm_sim __k
	local names "mean_tie sd_outstrength sd_instrength max_outstrength max_instrength transitivity reciprocity"
	local labs `" "Mean tie value" "SD out-strength" "SD in-strength" "Max out-strength" "Max in-strength" "Transitivity" "Reciprocity" "'
	tempname R
	matrix `R' = J(7, 6, .)
	di
	di as text "Goodness of fit: observed network against `nsim' networks simulated from the fitted `e(model)' model"
	di as text "{hline 20}{c TT}{hline 56}"
	di as text %19s "Statistic" " {c |}" %10s "Observed" %10s "Sim. mean" %10s "Sim. SD" %10s "2.5%" %10s "97.5%" %10s "P-value"
	di as text "{hline 20}{c +}{hline 56}"
	forvalues j = 1/7 {
		if `j' > 1 & `j' != 2 & `j' != 4 & `j' != 6 & !`dir' continue
		if `j' == 7 & !`dir' continue
		local ob = `OBS'[1, `j']
		if `ob' >= . continue
		mata: __v = select(st_matrix("`SIM'")[., `j'], st_matrix("`SIM'")[., `j'] :< .)
		mata: st_numscalar("__m", mean(__v)); st_numscalar("__s", sqrt(variance(__v)[1, 1])); st_numscalar("__p", (1 + sum(abs(__v :- mean(__v)) :>= abs(`ob' - mean(__v)) - 1e-12)) / (rows(__v) + 1))
		mata: __vs = sort(__v, 1); st_numscalar("__lo", __vs[max((1, ceil(0.025 * rows(__vs))))]); st_numscalar("__hi", __vs[min((rows(__vs), ceil(0.975 * rows(__vs))))])
		local lab : word `j' of `labs'
		di as text %19s "`lab'" " {c |}" as result %10.4f `ob' %10.4f scalar(__m) %10.4f scalar(__s) %10.4f scalar(__lo) %10.4f scalar(__hi) %10.3f scalar(__p)
		matrix `R'[`j', 1] = `ob'
		matrix `R'[`j', 2] = scalar(__m)
		matrix `R'[`j', 3] = scalar(__s)
		matrix `R'[`j', 4] = scalar(__lo)
		matrix `R'[`j', 5] = scalar(__hi)
		matrix `R'[`j', 6] = scalar(__p)
	}
	di as text "{hline 20}{c BT}{hline 56}"
	di as text "P-value: share of simulated statistics at least as far from their mean as the observed one (Monte Carlo, two-sided)."
	capture mata: mata drop __v __vs
	capture scalar drop __m __s __p __lo __hi
	matrix colnames `R' = observed simmean simsd lo95 hi95 pvalue
	matrix rownames `R' = `names'
	return matrix gof = `R'
	return scalar nsim = `nsim'
end

* estat bootstrap: parametric bootstrap of the block parameters with the memberships estimated afresh in every replicate
capture program drop _nwsbm_estat_boot
program _nwsbm_estat_boot, rclass
	version 14
	syntax [, REPs(integer 100) SEED(integer 1) MAPmembers RESTarts(integer 2) LEVel(cilevel)]
	if e(layers) < . | e(waves) < . {
		di as error "estat bootstrap is available for one-network fits"
		exit 198
	}
	_nwsbm_chk bootstrap
	_nwsbm_cxprep
	local cx = r(cx)
	local dcf = ("`e(degreecorrected)'" == "yes")
	if `reps' < 10 | `reps' > 5000 {
		di as error "reps() must be between 10 and 5000"
		exit 198
	}
	local q = e(Q)
	local dir = e(directed)
	local model = cond("`e(model)'" == "bernoulli", 0, cond("`e(model)'" == "poisson", 1, cond("`e(model)'" == "gaussian", 2, cond("`e(model)'" == "zipoisson", 3, 4))))
	local bvar = ("`e(blockvar)'" == "yes")
	local um = ("`mapmembers'" != "")
	capture mata: mata drop __nwsbm_bt
	local npc = e(ncov)
	if `npc' > 0 mata: __nwsbm_bt = SbmBoot(`reps', `dir', `model', `bvar', `um', `seed', `restarts', __nwsbm_xk, `cx', `dcf')
	else mata: __nwsbm_bt = SbmBoot(`reps', `dir', `model', `bvar', `um', `seed', `restarts', J(0, 0, .), `cx', `dcf')
	tempname PI AL SEP SEA LOP HIP
	matrix `PI' = e(pi)
	matrix `AL' = e(alpha)
	matrix `SEP' = `PI'
	matrix `LOP' = `PI'
	matrix `HIP' = `PI'
	matrix `SEA' = `AL'
	local lo = (100 - `level') / 200
	forvalues a = 1/`q' {
		forvalues c = 1/`q' {
			local col = (`a' - 1) * `q' + `c'
			mata: st_numscalar("__bm", mean(__nwsbm_bt[., `col'])); st_numscalar("__bs", sqrt(variance(__nwsbm_bt[., `col'])[1, 1])); __v = sort(__nwsbm_bt[., `col'], 1); st_numscalar("__bl", __v[max((1, ceil(`lo' * `reps')))]); st_numscalar("__bh", __v[min((`reps', ceil((1 - `lo') * `reps')))])
			matrix `SEP'[`a', `c'] = scalar(__bs)
			matrix `LOP'[`a', `c'] = scalar(__bl)
			matrix `HIP'[`a', `c'] = scalar(__bh)
		}
		mata: st_numscalar("__bs", sqrt(variance(__nwsbm_bt[., `q' * `q' + `a'])[1, 1]))
		matrix `SEA'[1, `a'] = scalar(__bs)
	}
	di
	di as text "Parametric bootstrap of the block parameters (`reps' networks drawn from the fitted model, `q' blocks refitted each time, blocks matched to the original ones)"
	di as text "{hline 14}{c TT}{hline 44}"
	di as text %13s "Parameter" " {c |}" %11s "Estimate" %11s "Boot. SE" %11s "[`level'% lower" %11s "upper]"
	di as text "{hline 14}{c +}{hline 44}"
	forvalues a = 1/`q' {
		forvalues c = 1/`q' {
			if !`dir' & `c' < `a' continue
			di as text %13s "pi[`a',`c']" " {c |}" as result %11.4f `PI'[`a', `c'] %11.4f `SEP'[`a', `c'] %11.4f `LOP'[`a', `c'] %11.4f `HIP'[`a', `c']
		}
	}
	forvalues a = 1/`q' {
		di as text %13s "alpha[`a']" " {c |}" as result %11.4f `AL'[1, `a'] %11.4f `SEA'[1, `a']
	}
	di as text "{hline 14}{c BT}{hline 44}"
	if `npc' > 0 {
		tempname BB SBB
		matrix `BB' = e(beta)
		matrix `SBB' = `BB'
		local cn : colnames `BB'
		di
		di as text "Covariate coefficients"
		di as text "{hline 14}{c TT}{hline 56}"
		di as text %13s "" " {c |}" %11s "Coef." %11s "Boot. SE" %11s "Cond. SE" %11s "[`level'% lower" %11s "upper]"
		di as text "{hline 14}{c +}{hline 56}"
		local j 0
		foreach c of local cn {
			local ++j
			local col = `q' * `q' + `q' + `j'
			mata: st_numscalar("__bs", sqrt(variance(__nwsbm_bt[., `col'])[1, 1])); __v = sort(__nwsbm_bt[., `col'], 1); st_numscalar("__bl", __v[max((1, ceil(`lo' * `reps')))]); st_numscalar("__bh", __v[min((`reps', ceil((1 - `lo') * `reps')))])
			matrix `SBB'[1, `j'] = scalar(__bs)
			di as text %13s abbrev("`c'", 13) " {c |}" as result %11.5f `BB'[1, `j'] %11.5f scalar(__bs) %11.5f e(se_beta)[1, `j'] %11.5f scalar(__bl) %11.5f scalar(__bh)
		}
		di as text "{hline 14}{c BT}{hline 56}"
		di as text "Boot. SE: parametric bootstrap with the memberships redrawn and the blocks refitted; Cond. SE: standard error given the estimated blocks (as in the fit)."
		return matrix se_beta = `SBB'
	}
	if inlist("`e(model)'", "zipoisson", "zigaussian") {
		tempname ZP SZ
		matrix `ZP' = e(zeroprob)
		matrix `SZ' = `ZP'
		di
		di as text "Probability of a structural zero"
		di as text "{hline 14}{c TT}{hline 22}"
		di as text %13s "Parameter" " {c |}" %11s "Estimate" %11s "Boot. SE"
		di as text "{hline 14}{c +}{hline 22}"
		forvalues a = 1/`q' {
			forvalues c = 1/`q' {
				local col = `q' * `q' + `q' + `npc' + (`a' - 1) * `q' + `c'
				mata: st_numscalar("__bs", sqrt(variance(__nwsbm_bt[., `col'])[1, 1]))
				matrix `SZ'[`a', `c'] = scalar(__bs)
				if !`dir' & `c' < `a' continue
				di as text %13s "zero[`a',`c']" " {c |}" as result %11.4f `ZP'[`a', `c'] %11.4f scalar(__bs)
			}
		}
		di as text "{hline 14}{c BT}{hline 22}"
		return matrix se_zeroprob = `SZ'
	}
	di as text "The standard errors include the uncertainty about the memberships; the percentile limits are those of the replicates."
	capture mata: mata drop __nwsbm_bt __v
	capture scalar drop __bm __bs __bl __bh
	return matrix se_pi = `SEP'
	return matrix lo_pi = `LOP'
	return matrix hi_pi = `HIP'
	return matrix se_alpha = `SEA'
	return scalar reps = `reps'
end

* full posterior predictive check: memberships drawn from the posterior, block parameters from their conjugate posterior given the draw (Beta(1,1), Gamma(1/2,0), flat prior with
* the scaled inverse chi-square for the Gaussian), a replicated network drawn from each parameter set; statistics of the replicate against the observed network
capture program drop _nwsbm_estat_ppc
program _nwsbm_estat_ppc, rclass
	syntax, NSIM(integer) SEED(integer)
	if `seed' >= 0 set seed `seed'
	local netname "`e(network)'"
	_nwsyntax `netname', max(1)
	local dir = e(directed)
	local model = cond("`e(model)'" == "bernoulli", 0, cond("`e(model)'" == "poisson", 1, cond("`e(model)'" == "gaussian", 2, cond("`e(model)'" == "zipoisson", 3, 4))))
	local bvar = ("`e(blockvar)'" == "yes")
	capture mata: mata drop __nwsbm_yo __nwsbm_sim
	mata: __nwsbm_yo = sbm_ymat(*(`netobj'->get_matrix()), `dir')
	mata: st_local("miss", strofreal(sum(__nwsbm_yo :>= .)))
	if `miss' > 0 {
		capture mata: mata drop __nwsbm_yo
		di as error "estat gof does not handle a network with missing ties"
		exit 198
	}
	tempname OBS SIM R
	mata: st_matrix("`OBS'", SbmStats(__nwsbm_yo, `dir'))
	local cx = ("`e(degreecorrected)'" == "yes" | e(ncov) > 0 | inlist("`e(model)'", "zipoisson", "zigaussian"))
	if `cx' mata: __nwsbm_sim = SbmPPC2(__nwsbm_yo, `dir', `nsim')
	else mata: __nwsbm_sim = SbmPPC(__nwsbm_yo, `dir', `model', `bvar', `nsim')
	mata: st_matrix("`SIM'", __nwsbm_sim)
	capture mata: mata drop __nwsbm_yo __nwsbm_sim
	_nwsbm_ppc_tab, obs(`OBS') sim(`SIM') nsim(`nsim') dir(`dir') res(`R') cx(`cx')
	return matrix ppc = `R'
	return scalar nsim = `nsim'
end

capture program drop _nwsbm_cxprep
program _nwsbm_cxprep, rclass
	local cx = ("`e(degreecorrected)'" == "yes" | e(ncov) > 0 | inlist("`e(model)'", "zipoisson", "zigaussian"))
	if `cx' {
		local nm "`e(network)'"
		_nwsyntax `nm', max(1)
		capture mata: mata drop __nwsbm_yo
		mata: __nwsbm_yo = sbm_ymat(*(`netobj'->get_matrix()), `=e(directed)')
		mata: SbmCtx(__nwsbm_yo, `=e(directed)')
		capture mata: mata drop __nwsbm_yo
	}
	return scalar cx = `cx'
end

* ---- multiplex and dynamic fits ----
capture program drop _nwsbm_multi_names
program _nwsbm_multi_names
	* the number of layers or waves into r-like locals of the caller
	c_local L = cond(e(layers) < ., e(layers), e(waves))
end

capture program drop _nwsbm_multi_fitted
program _nwsbm_multi_fitted
	syntax namelist(max=1), [REPLACE]
	local stub `namelist'
	_nwsbm_multi_names
	local dir = e(directed)
	local multi = (e(layers) < .)
	forvalues l = 1/`L' {
		capture mata: mata drop __nwsbm_out
		if `multi' mata: __nwsbm_out = __nwsbm_tau * st_matrix("e(pi`l')") * __nwsbm_tau'; _diag(__nwsbm_out, 0)
		else mata: __nwsbm_out = SbmFitted_dyn(`l')
		_nwsbm_mknet `stub'`l', valued `replace'
	}
	capture mata: mata drop __nwsbm_out
	di as text "Expected tie values of the fitted `e(model)' model stored as the valued networks {bf:`stub'1} ... {bf:`stub'`L'}" cond(`multi', ".", " (blocks fixed at the most probable ones of every wave).")
end

capture program drop _nwsbm_multi_simulate
program _nwsbm_multi_simulate
	syntax namelist(max=1), NSIM(integer) SEED(integer) [MAPmembers REPLACE]
	local stub `namelist'
	_nwsbm_multi_names
	local multi = (e(layers) < .)
	local dir = e(directed)
	local um = ("`mapmembers'" != "")
	if `nsim' < 1 | `nsim' > 10000 {
		di as error "nsim() must be between 1 and 10000"
		exit 198
	}
	if `seed' >= 0 set seed `seed'
	if `multi' local fams "`e(layer_models)'"
	forvalues s = 1/`nsim' {
		if `multi' mata: __nwsbm_z = SbmDrawZ(`um')
		else mata: __nwsbm_z = SbmDynZ(`um')
		forvalues l = 1/`L' {
			local nm = cond(`nsim' == 1, "`stub'`l'", "`stub'_`s'_`l'")
			capture mata: mata drop __nwsbm_out
			if `multi' {
				local f : word `l' of `fams'
				local fam = cond("`f'" == "bernoulli", 0, cond("`f'" == "poisson", 1, 2))
				mata: __nwsbm_out = SbmMultiSim(`l', __nwsbm_z, `fam', `dir')
				_nwsbm_mknet `nm', `=cond(`fam' == 0, "", "valued")' `replace'
			}
			else {
				mata: __nwsbm_out = SbmDynSim(`l', __nwsbm_z, `dir')
				_nwsbm_mknet `nm', `replace'
			}
		}
	}
	capture mata: mata drop __nwsbm_out __nwsbm_z
	di as text "`nsim' draw(s) from the fitted `e(model)' model stored as networks {bf:`stub'...} (one per " cond(`multi', "layer", "wave") ")."
end

capture program drop _nwsbm_multi_gof
program _nwsbm_multi_gof, rclass
	syntax, NSIM(integer) SEED(integer) [MAPmembers PPC]
	_nwsbm_multi_names
	local multi = (e(layers) < .)
	local dir = e(directed)
	local um = ("`mapmembers'" != "")
	if `nsim' < 10 | `nsim' > 10000 {
		di as error "nsim() must be between 10 and 10000"
		exit 198
	}
	if `seed' >= 0 set seed `seed'
	if `multi' local fams "`e(layer_models)'"
	local nets "`e(networks)'"
	forvalues l = 1/`L' {
		local net : word `l' of `nets'
		_nwsyntax `net', max(1)
		capture mata: mata drop __nwsbm_yl`l'
		mata: __nwsbm_yl`l' = sbm_ymat(*(`netobj'->get_matrix()), `dir')
		mata: st_local("miss", strofreal(sum(__nwsbm_yl`l' :>= .)))
		if `miss' > 0 {
			di as error "estat gof does not handle a network with missing ties"
			exit 198
		}
	}
	if "`ppc'" != "" {
		if !`multi' {
			di as error "estat gof, ppc after a dynamic fit is not available (the posterior memberships of every wave are not kept); use estat gof"
			exit 198
		}
		_nwsbm_multi_ppc, nsim(`nsim')
		return add
		exit
	}
	forvalues l = 1/`L' {
		capture mata: mata drop __nwsbm_sim`l'
		mata: __nwsbm_sim`l' = J(`nsim', 7, .)
	}
	forvalues s = 1/`nsim' {
		if `multi' mata: __nwsbm_z = SbmDrawZ(`um')
		else mata: __nwsbm_z = SbmDynZ(`um')
		forvalues l = 1/`L' {
			if `multi' {
				local f : word `l' of `fams'
				local fam = cond("`f'" == "bernoulli", 0, cond("`f'" == "poisson", 1, 2))
				mata: __nwsbm_sim`l'[`s', .] = SbmStats(SbmMultiSim(`l', __nwsbm_z, `fam', `dir'), `dir')
			}
			else mata: __nwsbm_sim`l'[`s', .] = SbmStats(SbmDynSim(`l', __nwsbm_z, `dir'), `dir')
		}
	}
	forvalues l = 1/`L' {
		tempname OBS SIM R`l'
		mata: st_matrix("`OBS'", SbmStats(__nwsbm_yl`l', `dir'))
		mata: st_matrix("`SIM'", __nwsbm_sim`l')
		di
		di as text "Layer / wave `l' (`: word `l' of `nets''):"
		_nwsbm_gof_tab, obs(`OBS') sim(`SIM') nsim(`nsim') dir(`dir') res(`R`l'')
		return matrix gof`l' = `R`l''
		capture mata: mata drop __nwsbm_yl`l' __nwsbm_sim`l'
	}
	capture mata: mata drop __nwsbm_z
	return scalar nsim = `nsim'
end

capture program drop _nwsbm_gof_tab
program _nwsbm_gof_tab
	syntax, OBS(name) SIM(name) NSIM(integer) DIR(integer) RES(name)
	local names "mean_tie sd_outstrength sd_instrength max_outstrength max_instrength transitivity reciprocity"
	local labs `" "Mean tie value" "SD out-strength" "SD in-strength" "Max out-strength" "Max in-strength" "Transitivity" "Reciprocity" "'
	matrix `res' = J(7, 6, .)
	di as text "{hline 20}{c TT}{hline 56}"
	di as text %19s "Statistic" " {c |}" %10s "Observed" %10s "Sim. mean" %10s "Sim. SD" %10s "2.5%" %10s "97.5%" %10s "P-value"
	di as text "{hline 20}{c +}{hline 56}"
	forvalues j = 1/7 {
		if `j' > 1 & `j' != 2 & `j' != 4 & `j' != 6 & !`dir' continue
		if `j' == 7 & !`dir' continue
		local ob = `obs'[1, `j']
		if `ob' >= . continue
		mata: __v = select(st_matrix("`sim'")[., `j'], st_matrix("`sim'")[., `j'] :< .)
		mata: st_numscalar("__m", mean(__v)); st_numscalar("__s", sqrt(variance(__v)[1, 1])); st_numscalar("__p", (1 + sum(abs(__v :- mean(__v)) :>= abs(`ob' - mean(__v)) - 1e-12)) / (rows(__v) + 1))
		mata: __vs = sort(__v, 1); st_numscalar("__lo", __vs[max((1, ceil(0.025 * rows(__vs))))]); st_numscalar("__hi", __vs[min((rows(__vs), ceil(0.975 * rows(__vs))))])
		local lab : word `j' of `labs'
		di as text %19s "`lab'" " {c |}" as result %10.4f `ob' %10.4f scalar(__m) %10.4f scalar(__s) %10.4f scalar(__lo) %10.4f scalar(__hi) %10.3f scalar(__p)
		matrix `res'[`j', 1] = `ob'
		matrix `res'[`j', 2] = scalar(__m)
		matrix `res'[`j', 3] = scalar(__s)
		matrix `res'[`j', 4] = scalar(__lo)
		matrix `res'[`j', 5] = scalar(__hi)
		matrix `res'[`j', 6] = scalar(__p)
	}
	di as text "{hline 20}{c BT}{hline 56}"
	capture mata: mata drop __v __vs
	capture scalar drop __m __s __p __lo __hi
	matrix colnames `res' = observed simmean simsd lo95 hi95 pvalue
	matrix rownames `res' = `names'
end

capture program drop _nwsbm_ppc_tab
program _nwsbm_ppc_tab
	syntax, OBS(name) SIM(name) NSIM(integer) DIR(integer) RES(name) CX(integer)
	local names "mean_tie sd_outstrength sd_instrength max_outstrength max_instrength transitivity reciprocity chi2_discrepancy"
	local labs `" "Mean tie value" "SD out-strength" "SD in-strength" "Max out-strength" "Max in-strength" "Transitivity" "Reciprocity" "Pearson discrepancy" "'
	matrix `res' = J(8, 6, .)
	di
	di as text "Posterior predictive check: observed network against `nsim' replicates (memberships and parameters drawn from the posterior)"
	di as text "{hline 20}{c TT}{hline 56}"
	di as text %19s "Statistic" " {c |}" %10s "Observed" %10s "Rep. mean" %10s "Rep. SD" %10s "2.5%" %10s "97.5%" %10s "PPP"
	di as text "{hline 20}{c +}{hline 56}"
	forvalues j = 1/8 {
		if `j' > 1 & `j' != 2 & `j' != 4 & `j' != 6 & `j' != 8 & !`dir' continue
		if `j' == 7 & !`dir' continue
		if `j' < 8 {
			local ob = `obs'[1, `j']
			mata: __v = st_matrix("`sim'")[., `j']
			mata: __o = J(`nsim', 1, `ob')
		}
		else {
			mata: __v = st_matrix("`sim'")[., 9]
			mata: __o = st_matrix("`sim'")[., 8]
		}
		mata: __k = (__v :< .) :& (__o :< .); __v = select(__v, __k); __o = select(__o, __k)
		mata: st_numscalar("__m", mean(__v)); st_numscalar("__s", sqrt(variance(__v)[1, 1])); st_numscalar("__ob", mean(__o))
		mata: st_numscalar("__p", (1 + sum(__v :>= __o :- 1e-12)) / (rows(__v) + 1))
		mata: __vs = sort(__v, 1); st_numscalar("__lo", __vs[max((1, ceil(0.025 * rows(__vs))))]); st_numscalar("__hi", __vs[min((rows(__vs), ceil(0.975 * rows(__vs))))])
		if scalar(__ob) >= . continue
		local lab : word `j' of `labs'
		di as text %19s "`lab'" " {c |}" as result %10.4f scalar(__ob) %10.4f scalar(__m) %10.4f scalar(__s) %10.4f scalar(__lo) %10.4f scalar(__hi) %10.3f scalar(__p)
		matrix `res'[`j', 1] = scalar(__ob)
		matrix `res'[`j', 2] = scalar(__m)
		matrix `res'[`j', 3] = scalar(__s)
		matrix `res'[`j', 4] = scalar(__lo)
		matrix `res'[`j', 5] = scalar(__hi)
		matrix `res'[`j', 6] = scalar(__p)
	}
	di as text "{hline 20}{c BT}{hline 56}"
	di as text "PPP: posterior predictive p-value, share of replicates with a statistic at least as large as the observed one (values near 0 or 1 signal misfit)."
	if `cx' di as text "Memberships are drawn from the posterior; the parameters are held at their estimates (no conjugate posterior for this model)."
	di as text "Pearson discrepancy: sum of squared Pearson residuals given the drawn memberships and parameters, observed network against replicate."
	capture mata: mata drop __v __vs __o __k
	capture scalar drop __m __s __p __lo __hi __ob
	matrix colnames `res' = observed repmean repsd lo95 hi95 ppp
	matrix rownames `res' = `names'
end

capture program drop _nwsbm_multi_ppc
program _nwsbm_multi_ppc, rclass
	syntax, NSIM(integer)
	_nwsbm_multi_names
	local dir = e(directed)
	local fams "`e(layer_models)'"
	local nets "`e(networks)'"
	forvalues l = 1/`L' {
		local net : word `l' of `nets'
		_nwsyntax `net', max(1)
		capture mata: mata drop __nwsbm_yl`l'
		mata: __nwsbm_yl`l' = sbm_ymat(*(`netobj'->get_matrix()), `dir')
		mata: __nwsbm_sim`l' = J(`nsim', 9, .)
	}
	forvalues s = 1/`nsim' {
		mata: __nwsbm_z = SbmPostZ()
		forvalues l = 1/`L' {
			local f : word `l' of `fams'
			local fam = cond("`f'" == "bernoulli", 0, cond("`f'" == "poisson", 1, 2))
			mata: __nwsbm_sim`l'[`s', .] = SbmPPCl(__nwsbm_yl`l', `l', __nwsbm_z, `fam', `dir')
		}
	}
	forvalues l = 1/`L' {
		tempname OBS R`l'
		mata: st_matrix("`OBS'", SbmStats(__nwsbm_yl`l', `dir'))
		mata: st_matrix("__nwsbm_simm", __nwsbm_sim`l')
		di
		di as text "Layer `l' (`: word `l' of `nets''):"
		_nwsbm_ppc_tab, obs(`OBS') sim(__nwsbm_simm) nsim(`nsim') dir(`dir') res(`R`l'') cx(1)
		return matrix ppc`l' = `R`l''
		capture mata: mata drop __nwsbm_yl`l' __nwsbm_sim`l'
	}
	capture matrix drop __nwsbm_simm
	capture mata: mata drop __nwsbm_z
	return scalar nsim = `nsim'
end
