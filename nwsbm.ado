*! version 1.4.0  09dec2026 nwsbm
* Copyright (C) 2026 Thomas U. Grund
* This file is part of nwsbm, a Stata package for stochastic block models. It follows the variational EM and the ICL of the R packages
* blockmodels and sbm and is written independently.
* nwsbm is free software: you can redistribute it and/or modify it under the terms of the GNU General
* Public License, version 3, as published by the Free Software Foundation. It is distributed in the hope
* that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
* or FITNESS FOR A PARTICULAR PURPOSE. See the file LICENSE for the full text.

capture program drop nwsbm
program nwsbm, eclass
	version 14
	gettoken sub rest : 0, parse(" ,")
	if "`sub'" == "version" {
		nwsbm_version
		exit
	}
	if "`sub'" == "" | substr(trim(`"`0'"'), 1, 1) == "," {
		if "`e(cmd)'" != "nwsbm" error 301
		syntax [, GENerate(string) replace]
		if "`generate'" != "" & e(waves) < . _nwsbm_gendyn `generate', `replace'
		else if "`generate'" != "" _nwsbm_generate `generate', `replace'
		if e(waves) < . & e(waves) > 0 _nwsbm_display_dyn
		else if e(layers) < . & e(layers) > 0 _nwsbm_display_multi
		else _nwsbm_display
		exit
	}
	syntax anything(name=netname) [, BLOCKs(numlist integer >=1 max=8) MAXBlocks(numlist integer >=0 max=8) MINBlocks(numlist integer >=1 max=8) ///
		MODel(string) DYNamic FIXEDparam SELFloops DEGREEcorrected SIGma2(real -1) SEED(string) RESTarts(integer -999) THReads(integer 0) FAST GREEDY BLOCKVar COMMONvar DEPendent ICL(string) COVariates(string) ABSDiff(string) SAMe(string) SIGNeddiff(string) ORDERblocks GENerate(string) replace noDISplay NODEcovariates(string) NODEcovariates2(string) NOCONStant GRoups(string)]
	if "`commonvar'" != "" & `: word count `netname'' < 2 {
		di as error "commonvar needs a multiplex fit (several networks)"
		exit 198
	}
	if "`dependent'" != "" & `: word count `netname'' < 2 {
		di as error "dependent needs a multiplex fit (several networks)"
		exit 198
	}
	if "`dynamic'`fixedparam'" != "" {
		if "`dynamic'" == "" {
			di as error "fixedparam needs the option dynamic"
			exit 198
		}
		if `: word count `netname'' < 2 | "`degreecorrected'`greedy'`blockvar'`commonvar'`dependent'`covariates'`absdiff'`same'`signed'`fast'`selfloops'`orderblocks'`nodecovariates'`nodecovariates2'`noconstant'`groups'" != "" | "`icl'" == "exact" | `sigma2' != -1 | ("`model'" != "" & "`model'" != "bernoulli") {
			di as error "{p 0 0 2}dynamic needs two or more binary networks (the waves, in time order) and takes only blocks(), maxblocks(), minblocks(), fixedparam, seed(), restarts(), generate() and replace.{p_end}"
			exit 198
		}
		_nwsbm_dynamic `netname', blocks(`blocks') maxblocks(`maxblocks') minblocks(`minblocks') seed(`seed') restarts(`restarts') generate(`generate') `replace' `fixedparam' `display'
		exit
	}
	if "`groups'" != "" & `: word count `netname'' < 2 {
		di as error "groups() needs several networks (a multipartite fit)"
		exit 198
	}
	if `: word count `netname'' > 1 {
		* two-mode networks or groups(): the multipartite model (networks between groups of actors)
		local __anytwo 0
		* _nwsyntax (core) overwrites the local selfloops with a property of the network
		local __uloops = ("`selfloops'" == "selfloops")
		local __allnets "`netname'"
		foreach __net of local __allnets {
			_nwsyntax `__net', max(1)
			if "`is2mode'" == "true" local __anytwo 1
		}
		local selfloops = cond(`__uloops', "selfloops", "")
		local netname "`__allnets'"
		if `__anytwo' & "`dependent'" != "" {
			if "`groups'`degreecorrected'`greedy'`covariates'`absdiff'`same'`signed'`fast'`nodecovariates'`nodecovariates2'`noconstant'`commonvar'`blockvar'`selfloops'" != "" | "`icl'" == "exact" | `sigma2' != -1 {
				di as error "{p 0 0 2}a dependent multiplex fit of two-mode layers does not take groups(), degreecorrected, greedy, covariates(), absdiff(), same(), signed, fast, nodecovariates(), commonvar, blockvar, selfloops, sigma2() or icl(exact).{p_end}"
				exit 198
			}
			_nwsbm_mpdep `netname', blocks(`blocks') maxblocks(`maxblocks') minblocks(`minblocks') model(`model') seed(`seed') restarts(`restarts') generate(`generate') `replace' `display'
			exit
		}
		if `__anytwo' | "`groups'" != "" {
			if "`degreecorrected'`greedy'`covariates'`absdiff'`same'`signed'`fast'`nodecovariates'`nodecovariates2'`noconstant'`commonvar'`dependent'" != "" | "`icl'" == "exact" | `sigma2' != -1 {
				di as error "{p 0 0 2}a multipartite fit (two-mode layers or groups()) does not take degreecorrected, greedy, covariates(), absdiff(), same(), signed, fast, nodecovariates() (R sbm has no membership covariates for several networks), commonvar, dependent, sigma2() or icl(exact).{p_end}"
				exit 198
			}
			_nwsbm_mpart `netname', groups(`groups') blocks(`blocks') maxblocks(`maxblocks') minblocks(`minblocks') model(`model') seed(`seed') restarts(`restarts') generate(`generate') `replace' `orderblocks' `selfloops' `blockvar' `display'
			exit
		}
		if "`degreecorrected'`greedy'`covariates'`absdiff'`same'`signed'`fast'`nodecovariates'`nodecovariates2'`noconstant'" != "" | "`icl'" == "exact" | `sigma2' != -1 {
			di as error "{p 0 0 2}a multiplex fit (several networks) does not take degreecorrected, greedy, covariates(), absdiff(), same(), signed, fast, nodecovariates() (R sbm has no membership covariates for several networks), sigma2() or icl(exact).{p_end}"
			exit 198
		}
		_nwsbm_multiplex `netname', blocks(`blocks') maxblocks(`maxblocks') minblocks(`minblocks') model(`model') seed(`seed') restarts(`restarts') generate(`generate') `replace' `orderblocks' `selfloops' `blockvar' `commonvar' `dependent' `display'
		exit
	}
	local __nb : word count `blocks'
	foreach __w of local maxblocks {
		if `__w' < 1 {
			di as error "maxblocks() must be a positive integer"
			error 198
		}
	}
	local __nmx : word count `maxblocks'
	local __nmn : word count `minblocks'
	if `__nb' > 2 | `__nmx' > 2 | `__nmn' > 2 {
		di as error "blocks(), maxblocks() and minblocks() take at most two numbers for a single network (the blocks of the two modes)"
		error 198
	}
	if "`model'" == "" local model "bernoulli"
	if !inlist("`model'", "bernoulli", "poisson", "gaussian", "zipoisson", "zigaussian") {
		di as error "model() must be bernoulli, poisson, gaussian, zipoisson or zigaussian"
		error 198
	}
	local __model = cond("`model'" == "bernoulli", 0, cond("`model'" == "poisson", 1, cond("`model'" == "gaussian", 2, cond("`model'" == "zipoisson", 3, 4))))
	local __zip = inlist("`model'", "zipoisson", "zigaussian")
	if `__zip' & ("`degreecorrected'`blockvar'`covariates'`absdiff'`same'`signeddiff'`greedy'" != "" | "`icl'" == "exact" | `sigma2' != -1) {
		di as error "{p 0 0 2}model(zipoisson) and model(zigaussian) do not take degreecorrected, blockvar, covariates(), absdiff(), same(), signeddiff(), greedy, icl(exact) or sigma2().{p_end}"
		error 198
	}
	if "`nodecovariates'`nodecovariates2'" != "" {
		if `__zip' | "`degreecorrected'`blockvar'`greedy'" != "" | "`icl'" == "exact" | `sigma2' != -1 {
			di as error "{p 0 0 2}nodecovariates() and nodecovariates2() (covariates of the block memberships) do not take model(zipoisson), model(zigaussian), degreecorrected, blockvar, greedy, icl(exact) or sigma2().{p_end}"
			error 198
		}
	}
	else if "`noconstant'" != "" {
		di as error "noconstant needs nodecovariates() or nodecovariates2()"
		error 198
	}
	if "`degreecorrected'" != "" & "`model'" != "poisson" {
		di as error "degreecorrected needs model(poisson)"
		error 198
	}
	if `sigma2' != -1 & ("`model'" != "gaussian" | `sigma2' <= 0) {
		di as error "sigma2() sets a fixed variance (a positive number) and needs model(gaussian)"
		error 198
	}
	if `sigma2' == -1 local sigma2 0
	if "`blockvar'" != "" & ("`model'" != "gaussian" | `sigma2' > 0 | "`degreecorrected'" != "") {
		di as error "blockvar needs model(gaussian) and cannot be combined with sigma2() or degreecorrected"
		error 198
	}
	if "`icl'" == "" local icl "blockmodels"
	if !inlist("`icl'", "blockmodels", "exact") {
		di as error "icl() must be blockmodels or exact"
		error 198
	}
	local __exact = ("`icl'" == "exact")
	if "`greedy'" != "" & !`__exact' {
		di as error "greedy (the greedy search on the exact ICL) needs icl(exact)"
		error 198
	}
	if "`greedy'" != "" & "`fast'" != "" {
		di as error "greedy and fast cannot be combined"
		error 198
	}
	if `__exact' & "`model'" == "gaussian" & ("`blockvar'" != "" | `sigma2' > 0) {
		di as error "{p 0 0 2}icl(exact) with model(gaussian) is available for one common estimated variance (not with blockvar or sigma2()).{p_end}"
		error 198
	}
	if "`greedy'" != "" & ("`model'" == "gaussian" | ("`model'" == "poisson" & "`degreecorrected'" == "")) {
		di as error "{p 0 0 2}greedy is available for model(bernoulli) and for model(poisson) with degreecorrected.{p_end}"
		error 198
	}
	if `__nb' >= 1 & `__nmx' >= 1 {
		di as error "blocks() and maxblocks() cannot be combined"
		error 198
	}
	local __anycov = ("`covariates'`absdiff'`same'`signeddiff'" != "")
	if `__anycov' & "`degreecorrected'" != "" & "`model'" != "poisson" {
		di as error "degreecorrected with covariates is available for model(poisson)"
		error 198
	}
	if `__anycov' & "`blockvar'" != "" {
		di as error "blockvar cannot be combined with covariates"
		error 198
	}
	if `__anycov' & `__exact' & ("`model'" != "gaussian" | "`degreecorrected'" != "") {
		di as error "icl(exact) with covariates is available for the Gaussian model of one-mode networks (one common variance)"
		error 198
	}
	if `restarts' != -999 & (`restarts' < 0 | `restarts' > 1000) {
		di as error "restarts() must be between 0 and 1000"
		error 198
	}
	if `threads' < 0 | `threads' > 256 {
		di as error "threads() must be between 1 and 256 (default: one thread per core)"
		error 198
	}
	if `"`seed'"' != "" {
		capture confirm integer number `seed'
		if _rc | real(`"`seed'"') < 0 | real(`"`seed'"') > 2147483647 {
			di as error "seed() must be an integer between 0 and 2147483647"
			error 198
		}
	}
	_nwsbm_libcheck
	set more off
	_nwsyntax `netname', max(1)
	local __kind = ("`is2mode'" == "true")
	if `__kind' == 0 & (`__nb' == 2 | `__nmx' == 2 | `__nmn' == 2) {
		di as error "{p 0 0 2}blocks(#1 #2), maxblocks(#1 #2) and minblocks(#1 #2) (row and column blocks) are for two-mode networks; `netname' is one-mode.{p_end}"
		error 198
	}
	if `__kind' & (`__nb' == 1 | `__nmx' == 1 | `__nmn' == 1) {
		di as error "{p 0 0 2}`netname' is a two-mode network: give two numbers, one for the blocks of mode 1 and one for mode 2 (for example blocks(3 2)).{p_end}"
		error 198
	}
	if `__kind' & `__exact' & "`degreecorrected'" == "" {
		di as error "{p 0 0 2}icl(exact) for a two-mode network is available for model(poisson) with degreecorrected (the model of R greed).{p_end}"
		error 198
	}
	if `nodes' < 3 {
		di as error "the network needs at least 3 actors"
		error 198
	}
	if "`generate'" != "" {
		capture confirm name `generate'
		if _rc {
			di as error "generate(): `generate' is not a valid variable name stub"
			error 198
		}
	}
	local __dir = (`__kind' == 0 & "`directed'" == "true")
	* the data matrix
	capture mata: mata drop __nwsbm_y
	if `__kind' {
		mata: sbm_setidx(`netobj'->get_modes())
		mata: __nwsbm_y = (*(`netobj'->get_matrix()))[__nwsbm_i1, __nwsbm_i2]
		mata: st_local("__n1", strofreal(rows(__nwsbm_y)))
		mata: st_local("__n2", strofreal(cols(__nwsbm_y)))
	}
	else {
		mata: __nwsbm_y = sbm_ymat(*(`netobj'->get_matrix()), `__dir')
		local __n1 = `nodes'
		local __n2 = `nodes'
	}
	mata: st_local("__bad", strofreal(sbm_checkvalues(__nwsbm_y, `__model')))
	if `__bad' == 1 {
		capture mata: mata drop __nwsbm_y
		di as error "model(`model') needs non-negative integer ties (counts)"
		error 198
	}
	if `__bad' == 2 {
		capture mata: mata drop __nwsbm_y
		di as error "{p 0 0 2}model(bernoulli) needs ties that are 0 or 1; `netname' has other values. Use model(poisson) (counts) or model(gaussian), or dichotomise it with {bf:nwreplace}.{p_end}"
		error 198
	}
	* default number of extra random starts per number of blocks: 10, fewer for large networks (the cost of every start grows with the number of ties)
	local __rdef = (`restarts' == -999)
	if `restarts' == -999 {
		local __big = max(`__n1', `__n2')
		local restarts = cond(`__big' > 1500, 2, cond(`__big' > 500, 4, 10))
		* validated grid (dev/restarts): for the plain one-mode Bernoulli model up to 500 actors 2 random starts (the spectral, split and merge starts and the merge pass stay) find the same number of blocks and an ICL within 0.5 of 10 starts in more than 99% of the networks
		if `__big' <= 500 & `__model' == 0 & !`__kind' & "`degreecorrected'" == "" & !`__anycov' & !`__exact' & "`nodecovariates'`nodecovariates2'" == "" local restarts = 2
	}
	* dyadic covariates
	local __p = 0
	capture mata: mata drop __nwsbm_x __nwsbm_xk
	mata: __nwsbm_x = J(0, 0, .)
	if `__anycov' {
		capture noisily _nwsbm_collect, covariates(`covariates') absdiff(`absdiff') same(`same') signeddiff(`signeddiff') kind(`__kind') dir(`__dir') nodes(`nodes')
		if _rc {
			local __rc = _rc
			capture mata: mata drop __nwsbm_y __nwsbm_x
			exit `__rc'
		}
		local __p = r(p)
		local __cnames `r(names)'
		if `__n1' * `__n2' > 9000000 {
			capture mata: mata drop __nwsbm_y __nwsbm_x
			di as error "{p 0 0 2}covariates need dense n x n matrices; a network with more than about 3000 actors is too large for them (see the help file).{p_end}"
			error 198
		}
		if `__n1' * `__n2' > 1000000 {
			di as text "{p 0 0 2}note: with covariates the computing time and memory grow with the square of the number of actors; this network has " `__n1' * `__n2' " cells (see the help file).{p_end}"
		}
	}
	* Bernoulli model with covariates: every start costs n x n x Q x Q evaluations, so fewer default starts
	if `__rdef' & `__p' > 0 & `__model' == 0 local restarts = min(`restarts', 4)
	* node covariates of the block memberships
	local __pc = 0
	local __pc2 = 0
	capture mata: mata drop __nwsbm_xn __nwsbm_xn2
	mata: __nwsbm_xn = J(0, 0, .)
	mata: __nwsbm_xn2 = J(0, 0, .)
	if "`nodecovariates2'" != "" & !`__kind' {
		capture mata: mata drop __nwsbm_y __nwsbm_x __nwsbm_xn __nwsbm_xn2
		di as error "nodecovariates2() is for two-mode networks (the covariates of the nodes of mode 2); use nodecovariates() for a one-mode network"
		error 198
	}
	foreach __md in 1 2 {
		local __vv "`nodecovariates'"
		if `__md' == 2 local __vv "`nodecovariates2'"
		if "`__vv'" == "" continue
		capture unab __vl : `__vv'
		if _rc {
			local __rc = _rc
			capture mata: mata drop __nwsbm_y __nwsbm_x __nwsbm_xn __nwsbm_xn2
			di as error "nodecovariates(): variable list `__vv' not found"
			exit `__rc'
		}
		mata: st_local("__ncrc", strofreal(sbm_nodecov(tokens("`__vl'"), `nodes', `__kind', `__md', ("`noconstant'" == "")))) 
		if `__ncrc' {
			capture mata: mata drop __nwsbm_y __nwsbm_x __nwsbm_xn __nwsbm_xn2
			if `__ncrc' == 1 di as error "a node covariate has missing values (node covariates must be complete)"
			else if `__ncrc' == 2 di as error "the dataset has fewer observations than the network has actors (the node attributes are the rows of the dataset)"
			else if `__ncrc' == 3 di as error "node covariates must be numeric variables (make dummy variables for categories)"
			else if `__ncrc' == 4 di as error "a node covariate is constant over the actors; drop it or use the constant (noconstant not given)"
			else if `__ncrc' == 5 di as error "the node covariates are collinear (with the constant)"
			else di as error "the node covariates (with the constant) are at least as many as the actors of the mode"
			error 198
		}
		local __cn = cond("`noconstant'" == "", "_cons ", "") + "`__vl'"
		if `__md' == 1 {
			local __pc : word count `__cn'
			local __ncn1 "`__cn'"
			local __ncv1 "`__vl'"
		}
		else {
			local __pc2 : word count `__cn'
			local __ncn2 "`__cn'"
			local __ncv2 "`__vl'"
		}
	}
	* ranges of block numbers
	local qmin = 1
	local q2min = 1
	if `__nb' >= 1 {
		local qmin = real(word("`blocks'", 1))
		local qmax = `qmin'
		if `__kind' {
			local q2min = real(word("`blocks'", 2))
			local q2max = `q2min'
		}
	}
	else {
		if `__nmn' >= 1 local qmin = real(word("`minblocks'", 1))
		if `__nmn' == 2 local q2min = real(word("`minblocks'", 2))
		local qmax = cond(`__nmx' >= 1, real(word("`maxblocks'", 1)), 0)
		if `qmax' == 0 local qmax = min(10, `__n1')
		if `__kind' {
			local q2max = cond(`__nmx' == 2, real(word("`maxblocks'", 2)), 0)
			if `q2max' == 0 local q2max = min(10, `__n2')
		}
	}
	if !`__kind' {
		local q2min = 0
		local q2max = 0
	}
	if `qmax' < `qmin' | (`__kind' & `q2max' < `q2min') {
		capture mata: mata drop __nwsbm_y
		di as error "maxblocks() must not be smaller than minblocks()"
		error 198
	}
	if `qmax' > `__n1' | `qmax' > 100 | (`__kind' & (`q2max' > `__n2' | `q2max' > 100)) {
		capture mata: mata drop __nwsbm_y
		di as error "{p 0 0 2}the number of blocks cannot exceed the number of actors (of the mode) or 100.{p_end}"
		error 198
	}
	if `"`seed'"' == "" local __seed = floor(runiform() * 2147483646) + 1
	else local __seed = `seed'
	local __gq = max(`qmax', cond(`__kind', `q2max', 0))
	if "`generate'" != "" & "`replace'" == "" {
		local __vars "`generate'"
		forvalues k = 1/`__gq' {
			local __vars `__vars' `generate'_p`k'
		}
		foreach __v of local __vars {
			capture confirm variable `__v', exact
			if !_rc {
				capture mata: mata drop __nwsbm_y
				di as error "variable {bf:`__v'} already exists; specify {bf:replace}"
				error 110
			}
		}
	}
	tempname TAB PI AL BS AL2 BS2 BETA
	local __fast = ("`fast'" != "") + 2 * ("`greedy'" != "")
	local __dc = ("`degreecorrected'" != "")
	local __ord = ("`orderblocks'" != "")
	local __bvar = ("`blockvar'" != "")
	capture noisily mata: (void) SbmFit(__nwsbm_y, `__dir', `__model', `__kind', `__dc', `qmin', `qmax', `q2min', `q2max', `__seed', `restarts', `sigma2', `threads', `__fast', `__exact', `__ord', `__bvar', __nwsbm_x, "`TAB'", "`PI'", "`AL'", "`BS'", "`AL2'", "`BS2'", "`BETA'")
	local __rc = _rc
	mata: st_local("__nmiss", strofreal(sum(__nwsbm_y :>= .) / (1 + (!`__dir' & !`__kind'))))
	if `__rc' == 0 & `__p' > 0 & !`__kind' mata: __nwsbm_xk = __nwsbm_x
	capture mata: mata drop __nwsbm_y __nwsbm_x __nwsbm_xn __nwsbm_xn2
	if `__rc' exit `__rc'
	local __q = scalar(__nwsbm_Q)
	local __q2 = scalar(__nwsbm_Q2)
	local __sig = scalar(__nwsbm_sigma2)
	capture scalar drop __nwsbm_Q __nwsbm_Q2 __nwsbm_sigma2
	* row of the selected fit in the table
	local __ic = cond(`__kind', 3, 2)
	local __row = 1
	forvalues r = 1/`=rowsof(`TAB')' {
		if `TAB'[`r', 1] == `__q' & (`__kind' == 0 | `TAB'[`r', 2] == `__q2') local __row = `r'
	}
	ereturn clear
	ereturn scalar N = `nodes'
	ereturn scalar Q = `__q'
	if `__kind' {
		ereturn scalar Q1 = `__q'
		ereturn scalar Q2 = `__q2'
		ereturn scalar N1 = `__n1'
		ereturn scalar N2 = `__n2'
	}
	ereturn scalar ICL = `TAB'[`__row', `__ic']
	ereturn scalar J = `TAB'[`__row', `__ic' + 1]
	ereturn scalar PL = `TAB'[`__row', `__ic' + 2]
	ereturn scalar H = `TAB'[`__row', `__ic' + 3]
	ereturn scalar npar = `TAB'[`__row', `__ic' + 4]
	ereturn scalar directed = `__dir'
	ereturn scalar n_missing = `__nmiss'
	ereturn scalar seed = `__seed'
	ereturn scalar restarts = `restarts'
	if inlist("`model'", "gaussian", "zigaussian") ereturn scalar sigma2 = `__sig'
	ereturn local cmd "nwsbm"
	ereturn local estat_cmd "nwsbm_estat"
	ereturn local model "`model'"
	ereturn local network "`netname'"
	ereturn local icltype "`icl'"
	if `__exact' ereturn scalar ICLbm = `TAB'[`__row', cond(`__kind', 8, 7)]
	ereturn scalar ncov = `__p'
	ereturn local blockvar = cond(`__bvar', "yes", "no")
	ereturn local greedy = cond("`greedy'" != "", "yes", "no")
	if `__pc' > 0 {
		tempname NB
		matrix `NB' = __nwsbm_Bn
		capture matrix drop __nwsbm_Bn
		matrix rownames `NB' = `__ncn1'
		local __bnn ""
		forvalues k = 1/`__q' {
			local __bnn `__bnn' b`k'
		}
		matrix colnames `NB' = `__bnn'
		ereturn matrix nodecov = `NB'
		ereturn local nodecovariates "`__ncv1'"
		ereturn scalar npc = `__pc'
	}
	if `__pc2' > 0 {
		tempname NG
		matrix `NG' = __nwsbm_Gn
		capture matrix drop __nwsbm_Gn
		matrix rownames `NG' = `__ncn2'
		local __bnn2 ""
		forvalues k = 1/`__q2' {
			local __bnn2 `__bnn2' c`k'
		}
		matrix colnames `NG' = `__bnn2'
		ereturn matrix nodecov2 = `NG'
		ereturn local nodecovariates2 "`__ncv2'"
		ereturn scalar npc2 = `__pc2'
	}
	if `__p' > 0 {
		matrix colnames `BETA' = `__cnames'
		matrix rownames `BETA' = beta
		tempname VB SB
		matrix `VB' = __nwsbm_V
		capture matrix drop __nwsbm_V
		matrix colnames `VB' = `__cnames'
		matrix rownames `VB' = `__cnames'
		matrix `SB' = `BETA'
		forvalues j = 1/`__p' {
			matrix `SB'[1, `j'] = cond(`VB'[`j', `j'] < ., sqrt(`VB'[`j', `j']), .)
		}
		ereturn matrix beta = `BETA'
		ereturn matrix se_beta = `SB'
		ereturn matrix V_beta = `VB'
		ereturn local covariates "`__cnames'"
	}
	ereturn local degreecorrected = cond(`__dc', "yes", "no")
	ereturn local membership = cond(`__kind', "LBM", cond(`__dir', "SBM", "SBM_sym"))
	if `__kind' & `__exact' matrix colnames `TAB' = Q1 Q2 ICL J PL H npar ICLbm
	else if `__kind' matrix colnames `TAB' = Q1 Q2 ICL J PL H npar
	else if `__exact' matrix colnames `TAB' = Q ICL J PL H npar ICLbm
	else matrix colnames `TAB' = Q ICL J PL H npar
	forvalues k = 1/`__q' {
		local __bn `__bn' b`k'
	}
	if `__kind' {
		forvalues k = 1/`__q2' {
			local __bn2 `__bn2' c`k'
		}
		matrix rownames `PI' = `__bn'
		matrix colnames `PI' = `__bn2'
		matrix colnames `AL2' = `__bn2'
		matrix colnames `BS2' = `__bn2'
		ereturn matrix alpha2 = `AL2'
		ereturn matrix blocksize2 = `BS2'
	}
	else {
		matrix rownames `PI' = `__bn'
		matrix colnames `PI' = `__bn'
	}
	matrix colnames `AL' = `__bn'
	matrix colnames `BS' = `__bn'
	if `__bvar' | `__zip' {
		tempname S2B
		matrix `S2B' = __nwsbm_S2
		capture matrix drop __nwsbm_S2
		matrix rownames `S2B' = `__bn'
		matrix colnames `S2B' = `=cond(`__kind', "`__bn2'", "`__bn'")'
		if `__zip' ereturn matrix zeroprob = `S2B'
		else ereturn matrix sigma2_block = `S2B'
	}
	ereturn matrix pi = `PI'
	ereturn matrix alpha = `AL'
	ereturn matrix blocksize = `BS'
	ereturn matrix ICLtable = `TAB'
	if "`generate'" != "" _nwsbm_generate `generate', `replace'
	if "`display'" != "nodisplay" _nwsbm_display
end

* multipartite fit: networks between groups of actors (several two-mode networks on the same two groups, or groups() for a general layout)
capture program drop _nwsbm_mpart
program _nwsbm_mpart, eclass
	syntax anything(name=nets), [GRoups(string) BLOCKs(string) MAXBlocks(string) MINBlocks(string) MODel(string) SEED(string) RESTarts(integer -999) GENerate(string) replace ORDERblocks SELFloops BLOCKVar noDISplay]
	_nwsbm_libcheck
	set more off
	local userloops = ("`selfloops'" == "selfloops")
	local M : word count `nets'
	if "`model'" == "" {
		forvalues l = 1/`M' {
			local model "`model' bernoulli"
		}
	}
	if `: word count `model'' == 1 {
		local m1 "`model'"
		local model ""
		forvalues l = 1/`M' {
			local model "`model' `m1'"
		}
	}
	if `: word count `model'' != `M' {
		di as error "model() needs one family for all networks or one for each of the `M' networks"
		exit 198
	}
	local mnum ""
	local nga 0
	foreach m of local model {
		if !inlist("`m'", "bernoulli", "poisson", "gaussian") {
			di as error "model() must be bernoulli, poisson or gaussian"
			exit 198
		}
		if "`m'" == "gaussian" local ++nga
		local mnum "`mnum' `=cond("`m'" == "bernoulli", 0, cond("`m'" == "poisson", 1, 2))'"
	}
	if "`blockvar'" != "" & `nga' == 0 {
		di as error "blockvar needs at least one network with model(gaussian)"
		exit 198
	}
	if "`seed'" == "" local seed 0
	if `restarts' == -999 local restarts 10
	* the groups of the networks
	local defgroups = ("`groups'" == "")
	if `defgroups' {
		forvalues l = 1/`M' {
			local groups "`groups' b/c"
		}
	}
	if `: word count `groups'' != `M' {
		di as error "groups() needs one entry for each of the `M' networks (a label for a one-mode network, label1/label2 for a two-mode network)"
		exit 198
	}
	local labels ""
	local K 0
	local gA ""
	local gB ""
	local l 0
	foreach tok of local groups {
		local ++l
		local p = strpos("`tok'", "/")
		if `p' {
			local a = substr("`tok'", 1, `p' - 1)
			local b = substr("`tok'", `p' + 1, .)
		}
		else {
			local a "`tok'"
			local b "`tok'"
		}
		foreach x in `a' `b' {
			capture confirm name `x'
			if _rc | strlen("`x'") > 20 {
				di as error "groups(): `x' is not a valid label (letters, digits and underscore, at most 20 characters)"
				exit 198
			}
		}
		if `p' & "`a'" == "`b'" {
			di as error "groups(): the two modes of a two-mode network must belong to different groups"
			exit 198
		}
		foreach x in `a' `b' {
			local found 0
			local kk 0
			foreach lab of local labels {
				local ++kk
				if "`lab'" == "`x'" {
					local found `kk'
				}
			}
			if !`found' {
				local labels `labels' `x'
				local ++K
				local found `K'
			}
			if "`x'" == "`a'" local ia `found'
			if "`x'" == "`b'" local ib `found'
		}
		local gA `gA' `ia'
		local gB `gB' `ib'
	}
	if `K' > 8 {
		di as error "at most 8 groups"
		exit 198
	}
	* data
	capture mata: mata drop __nwsbm_mpblob __nwsbm_mpdim
	mata: sbm_mp_reset()
	local netinfo ""
	local ng : word count `labels'
	forvalues k = 1/`K' {
		local nk`k' 0
	}
	local l 0
	foreach net of local nets {
		local ++l
		_nwsyntax `net', max(1)
		local a : word `l' of `gA'
		local b : word `l' of `gB'
		local two = ("`is2mode'" == "true")
		if `two' != (`a' != `b') {
			di as error "groups(): network `net' is " cond(`two', "two-mode but its entry names one group", "one-mode but its entry names two groups")
			exit 198
		}
		if `two' {
			mata: sbm_setidx(`netobj'->get_modes())
			mata: st_local("__n1", strofreal(rows(__nwsbm_i1)))
			mata: st_local("__n2", strofreal(rows(__nwsbm_i2)))
			if `defgroups' {
				if `l' == 1 {
					mata: __nwsbm_i1b = __nwsbm_i1
					mata: __nwsbm_i2b = __nwsbm_i2
				}
				else {
					mata: st_local("__same", strofreal(rows(__nwsbm_i1) == rows(__nwsbm_i1b) & rows(__nwsbm_i2) == rows(__nwsbm_i2b) ? (all(__nwsbm_i1 :== __nwsbm_i1b) & all(__nwsbm_i2 :== __nwsbm_i2b)) : 0))
					if `__same' != 1 {
						di as error "all two-mode layers must have the same actors in the same two modes"
						exit 198
					}
				}
			}
			local nodesA = `__n1'
			local nodesB = `__n2'
			mata: __nwsbm_mpy = (*(`netobj'->get_matrix()))[__nwsbm_i1, __nwsbm_i2]
			local dd 1
		}
		else {
			local nodesA = `nodes'
			local nodesB = `nodes'
			local dd = ("`directed'" == "true")
			mata: __nwsbm_mpy = sbm_ymat(*(`netobj'->get_matrix()), `dd')
		}
		mata: st_local("__bad", strofreal(sbm_checkvalues(__nwsbm_mpy, `: word `l' of `mnum'')))
		if `__bad' == 1 {
			di as error "network `net': model(poisson) needs non-negative integer ties (counts)"
			exit 198
		}
		mata: sbm_mp_push(__nwsbm_mpy)
		capture mata: mata drop __nwsbm_mpy
		foreach pair in "`a' `nodesA'" "`b' `nodesB'" {
			local g : word 1 of `pair'
			local nn : word 2 of `pair'
			if `nk`g'' == 0 local nk`g' = `nn'
			else if `nk`g'' != `nn' {
				di as error "groups(): group `: word `g' of `labels'' has " `nk`g'' " actors in one network and `nn' in network `net'"
				exit 198
			}
		}
		local netinfo "`netinfo' `a' `b' `dd' `: word `l' of `mnum''"
	}
	* number of blocks
	local nbl : word count `blocks'
	local nmx : word count `maxblocks'
	local nmn : word count `minblocks'
	if `nbl' & `nmx' {
		di as error "blocks() and maxblocks() cannot be combined"
		exit 198
	}
	foreach opt in nbl nmx nmn {
		if ``opt'' > 1 & ``opt'' != `K' {
			di as error "blocks(), maxblocks() and minblocks() need one number (for all groups) or one number for each of the `K' groups (`labels')"
			exit 198
		}
	}
	local defmax = cond(`K' <= 2, 6, cond(`K' == 3, 4, 3))
	local qminv ""
	local qmaxv ""
	local nv ""
	forvalues k = 1/`K' {
		local nv `nv' `nk`k''
		local qn = 1
		local qx = min(`defmax', `nk`k'')
		if `nbl' {
			local qn = real(word("`blocks'", cond(`nbl' == 1, 1, `k')))
			local qx = `qn'
		}
		else {
			if `nmn' local qn = real(word("`minblocks'", cond(`nmn' == 1, 1, `k')))
			if `nmx' local qx = real(word("`maxblocks'", cond(`nmx' == 1, 1, `k')))
		}
		if `qn' < 1 | `qx' < `qn' | `qn' >= . | `qx' >= . | `qx' > `nk`k'' {
			di as error "the numbers of blocks must be positive integers, minblocks() not above maxblocks(), and not above the number of actors of the group"
			exit 198
		}
		local qminv `qminv' `qn'
		local qmaxv `qmaxv' `qx'
	}
	local ncell 1
	forvalues k = 1/`K' {
		local ncell = `ncell' * (`: word `k' of `qmaxv'' - `: word `k' of `qminv'' + 1)
	}
	if `ncell' > 4000 {
		di as error "{p 0 0 2}too many combinations of numbers of blocks (`ncell'); restrict maxblocks() or give blocks().{p_end}"
		exit 198
	}
	local netmat ""
	local ni : word count `netinfo'
	local mm 0
	forvalues j = 1(4)`ni' {
		local row "`: word `j' of `netinfo'', `: word `=`j'+1' of `netinfo'', `: word `=`j'+2' of `netinfo'', `: word `=`j'+3' of `netinfo''"
		local netmat `netmat'`=cond(`mm' > 0, " \ ", "")'`row'
		local ++mm
	}
	tempname TAB
	local nvc = subinstr(trim("`nv'"), " ", ",", .)
	local qnc = subinstr(trim("`qminv'"), " ", ",", .)
	local qxc = subinstr(trim("`qmaxv'"), " ", ",", .)
	capture noisily mata: (void) SbmMPFit((`nvc'), (`qnc'), (`qxc'), (`netmat'), `userloops', `=("`blockvar'" != "")', `seed', `restarts', `=("`orderblocks'" != "")', "__nwsbm_mp")
	local __rc = _rc
	capture mata: mata drop __nwsbm_mpblob __nwsbm_mpdim __nwsbm_i1b __nwsbm_i2b
	if `__rc' exit `__rc'
	matrix `TAB' = __nwsbm_mptab
	capture matrix drop __nwsbm_mptab
	local Qm = __nwsbm_mpQ[1, 1]
	local bestrow 1
	forvalues r = 1/`=rowsof(`TAB')' {
		if `TAB'[`r', `K' + 1] > `TAB'[`bestrow', `K' + 1] + 1e-9 * abs(`TAB'[`bestrow', `K' + 1]) local bestrow `r'
	}
	tempname QV
	matrix `QV' = __nwsbm_mpQ
	capture matrix drop __nwsbm_mpQ
	local cn ""
	forvalues k = 1/`K' {
		local cn `cn' Q`k'
	}
	matrix colnames `TAB' = `cn' ICL J PL H npar
	* membership probabilities of the groups for estat and generate()
	mata: __nwsbm_tau = sbm_tg(1)
	mata: __nwsbm_tau2 = sbm_tg(`=min(2, `K')')
	if `defgroups' {
		mata: sbm_setidx(`netobj'->get_modes())
	}
	local first : word 1 of `nets'
	ereturn clear
	ereturn scalar K = `K'
	ereturn scalar layers = `M'
	ereturn scalar ICL = `TAB'[`bestrow', `K' + 1]
	ereturn scalar J = `TAB'[`bestrow', `K' + 2]
	ereturn scalar PL = `TAB'[`bestrow', `K' + 3]
	ereturn scalar H = `TAB'[`bestrow', `K' + 4]
	ereturn scalar npar = `TAB'[`bestrow', `K' + 5]
	ereturn scalar n_missing = 0
	ereturn scalar ncov = 0
	ereturn scalar seed = `seed'
	ereturn scalar restarts = `restarts'
	local Ntot 0
	forvalues k = 1/`K' {
		local Ntot = `Ntot' + `nk`k''
		ereturn scalar Q`k' = `QV'[1, `k']
		ereturn scalar N`k' = `nk`k''
	}
	ereturn scalar N = cond(`defgroups', `Ntot', `Ntot')
	ereturn scalar Q = `QV'[1, 1]
	if `defgroups' ereturn scalar Q2 = `QV'[1, 2]
	ereturn scalar directed = 0
	ereturn local cmd "nwsbm"
	ereturn local estat_cmd "nwsbm_estat"
	ereturn local model "multipartite"
	ereturn local groups "`labels'"
	ereturn local layer_models "`model'"
	ereturn local network "`first'"
	ereturn local networks "`nets'"
	ereturn local netgroups "`groups'"
	ereturn local icltype "blockmodels"
	ereturn local blockvar = cond("`blockvar'" != "", "yes", "no")
	ereturn local commonvar "no"
	ereturn local greedy "no"
	ereturn local degreecorrected "no"
	ereturn local membership = cond(`defgroups', "LBM", "MBM")
	ereturn local bipartite = cond(`defgroups', "yes", "no")
	forvalues k = 1/`K' {
		local lab : word `k' of `labels'
		local bn ""
		forvalues q = 1/`=`QV'[1, `k']' {
			local bn `bn' `lab'`q'
		}
		tempname AL`k' BS`k'
		matrix `AL`k'' = __nwsbm_mpal`k'
		matrix `BS`k'' = __nwsbm_mpbs`k'
		capture matrix drop __nwsbm_mpal`k' __nwsbm_mpbs`k'
		matrix colnames `AL`k'' = `bn'
		matrix colnames `BS`k'' = `bn'
		local bnames`k' "`bn'"
		ereturn matrix alpha`k' = `AL`k''
		ereturn matrix blocksize`k' = `BS`k''
	}
	tempname S2
	matrix `S2' = __nwsbm_mps2
	capture matrix drop __nwsbm_mps2
	local l 0
	foreach net of local nets {
		local ++l
		local a : word `l' of `gA'
		local b : word `l' of `gB'
		tempname P`l'
		matrix `P`l'' = __nwsbm_mppi`l'
		capture matrix drop __nwsbm_mppi`l'
		matrix rownames `P`l'' = `bnames`a''
		matrix colnames `P`l'' = `bnames`b''
		ereturn matrix pi`l' = `P`l''
		if "`blockvar'" != "" {
			tempname SB`l'
			matrix `SB`l'' = __nwsbm_mpsg`l'
			capture matrix drop __nwsbm_mpsg`l'
			matrix rownames `SB`l'' = `bnames`a''
			matrix colnames `SB`l'' = `bnames`b''
			ereturn matrix sigma2_`l' = `SB`l''
		}
	}
	matrix colnames `S2' = `nets'
	ereturn matrix sigma2 = `S2'
	ereturn matrix ICLtable = `TAB'
	if "`generate'" != "" {
		if `defgroups' _nwsbm_generate `generate', `replace'
		else _nwsbm_genmp `generate', `replace'
	}
	if "`display'" != "nodisplay" _nwsbm_display_mp
end

capture program drop _nwsbm_genmp
program _nwsbm_genmp
	syntax name(name=stub), [replace]
	local K = e(K)
	local labels "`e(groups)'"
	local nmax 0
	forvalues k = 1/`K' {
		if e(N`k') > `nmax' local nmax = e(N`k')
	}
	forvalues k = 1/`K' {
		local lab : word `k' of `labels'
		capture confirm variable `stub'_`lab', exact
		if !_rc & "`replace'" == "" {
			di as error "variable {bf:`stub'_`lab'} already exists; specify {bf:replace}"
			exit 110
		}
	}
	forvalues k = 1/`K' {
		local lab : word `k' of `labels'
		capture drop `stub'_`lab'
		forvalues q = 1/`=e(Q`k')' {
			capture drop `stub'_`lab'_p`q'
		}
	}
	qui if _N < `nmax' {
		set obs `nmax'
	}
	forvalues k = 1/`K' {
		local lab : word `k' of `labels'
		qui gen double `stub'_`lab' = .
		label var `stub'_`lab' "nwsbm block (MAP), group `lab'"
		forvalues q = 1/`=e(Q`k')' {
			qui gen double `stub'_`lab'_p`q' = .
			label var `stub'_`lab'_p`q' "nwsbm P(`lab' block `q')"
		}
		mata: sbm_mpstore("`stub'_`lab'", `k')
	}
	di as text "{p 0 0 2}Group memberships are stored in the first rows of {bf:`stub'_}{it:group} and {bf:`stub'_}{it:group}{bf:_p}{it:q}: row i belongs to actor i of the group (the order of its networks).{p_end}"
end

capture program drop _nwsbm_display_mp
program _nwsbm_display_mp
	local K = e(K)
	di
	di as text "Multipartite stochastic block model, " as result e(layers) as text " networks (" as result "`e(networks)'" as text ")"
	di as text "Groups: " as result "`e(groups)'" as text _col(60) "Families" _col(70) "= " as result "`e(layer_models)'"
	if "`e(blockvar)'" == "yes" di as text "Gaussian variance: one for every pair of blocks and network"
	di as text _col(60) "ICL" _col(70) "= " as result %9.2f e(ICL)
	di as text _col(56) "Lower bound J" _col(70) "= " as result %9.2f e(J)
	forvalues k = 1/`K' {
		local lab : word `k' of `e(groups)'
		di as text "Group " as result "`lab'" as text _col(60) "Actors" _col(70) "= " as result %9.0g e(N`k') as text _n _col(60) "Blocks" _col(70) "= " as result %9.0g e(Q`k')
	}
	tempname T
	matrix `T' = e(ICLtable)
	if rowsof(`T') > 1 {
		di
		local w = 12 * 4 + 13
		di as text "{hline 13}{c TT}{hline 48}"
		di as text %12s "Blocks" " {c |}" %12s "ICL" %12s "J" %12s "PL" %12s "parameters"
		di as text "{hline 13}{c +}{hline 48}"
		forvalues r = 1/`=rowsof(`T')' {
			local lab ""
			local sel 1
			forvalues k = 1/`K' {
				local lab `lab'`=cond(`k' > 1, " x ", "")'`=`T'[`r', `k']'
				if `T'[`r', `k'] != e(Q`k') local sel 0
			}
			local mark = cond(`sel', "*", " ")
			di as text %11s "`lab'`mark'" " {c |}" as result %12.2f `T'[`r', `K' + 1] %12.2f `T'[`r', `K' + 2] %12.2f `T'[`r', `K' + 3] %12.0f `T'[`r', `K' + 5]
		}
		di as text "{hline 13}{c BT}{hline 48}"
		di as text "* selected by the largest ICL"
	}
	forvalues k = 1/`K' {
		local lab : word `k' of `e(groups)'
		di
		di as text "Block sizes of group `lab':"
		matrix list e(blocksize`k'), noheader format(%9.0f)
	}
	forvalues l = 1/`=e(layers)' {
		di
		di as text "Block parameters of network `l' (`: word `l' of `e(networks)''), from the blocks of the first group to those of the second:"
		matrix list e(pi`l'), noheader format(%9.4f)
	}
end

* dependent multiplex of two-mode layers (R sbm estimateMultiplexSBM(dependent = TRUE) on bipartite layers)
capture program drop _nwsbm_mpdep
program _nwsbm_mpdep, eclass
	syntax anything(name=nets), [BLOCKs(string) MAXBlocks(string) MINBlocks(string) MODel(string) SEED(string) RESTarts(integer -999) GENerate(string) replace noDISplay]
	_nwsbm_libcheck
	set more off
	local L : word count `nets'
	if "`model'" == "" local model "bernoulli"
	if `: word count `model'' == 1 {
		local m1 "`model'"
		local model ""
		forvalues l = 1/`L' {
			local model "`model' `m1'"
		}
	}
	if `: word count `model'' != `L' {
		di as error "model() needs one family for all layers or one for each of the `L' layers"
		exit 198
	}
	local model = trim("`model'")
	local kind -1
	local allb 1
	local allg 1
	foreach m of local model {
		if "`m'" != "gaussian" local allg 0
		if "`m'" != "bernoulli" local allb 0
	}
	if `allb' & `L' == 2 local kind 0
	if `allg' local kind 1
	if `kind' < 0 {
		di as error "dependent layers need exactly two Bernoulli layers or any number of Gaussian layers"
		exit 198
	}
	if "`seed'" == "" local seed 0
	if `restarts' == -999 local restarts 10
	local l 0
	local ycat ""
	foreach net of local nets {
		local ++l
		_nwsyntax `net', max(1)
		if "`is2mode'" != "true" {
			di as error "a dependent multiplex fit of two-mode layers needs all layers two-mode"
			exit 198
		}
		mata: sbm_setidx(`netobj'->get_modes())
		if `l' == 1 {
			mata: __nwsbm_i1b = __nwsbm_i1
			mata: __nwsbm_i2b = __nwsbm_i2
			mata: st_local("__n1", strofreal(rows(__nwsbm_i1)))
			mata: st_local("__n2", strofreal(rows(__nwsbm_i2)))
			local first "`net'"
		}
		else {
			mata: st_local("__same", strofreal(rows(__nwsbm_i1) == rows(__nwsbm_i1b) & rows(__nwsbm_i2) == rows(__nwsbm_i2b) ? (all(__nwsbm_i1 :== __nwsbm_i1b) & all(__nwsbm_i2 :== __nwsbm_i2b)) : 0))
			if `__same' != 1 {
				di as error "all two-mode layers must have the same actors in the same two modes"
				exit 198
			}
		}
		capture mata: mata drop __nwsbm_dl`l'
		mata: __nwsbm_dl`l' = (*(`netobj'->get_matrix()))[__nwsbm_i1, __nwsbm_i2]
		local ycat "`ycat'`=cond(`l' > 1, ", ", "")'__nwsbm_dl`l'"
	}
	local n1 = `__n1'
	local n2 = `__n2'
	capture mata: mata drop __nwsbm_ycat
	mata: __nwsbm_ycat = (`ycat')
	forvalues l = 1/`L' {
		capture mata: mata drop __nwsbm_dl`l'
	}
	mata: st_local("__nmiss", strofreal(sum(__nwsbm_ycat :>= .)))
	foreach opt in blocks maxblocks minblocks {
		if `: word count ``opt''' > 2 {
			di as error "`opt'() takes one number (both modes) or two (mode 1 and mode 2)"
			exit 198
		}
	}
	if "`blocks'" != "" & "`maxblocks'" != "" {
		di as error "blocks() and maxblocks() cannot be combined"
		exit 198
	}
	forvalues m = 1/2 {
		local nn = cond(`m' == 1, `n1', `n2')
		local qn = 1
		local qx = min(4, `nn')
		if "`blocks'" != "" {
			local qn = real(word("`blocks'", min(`m', `: word count `blocks'')))
			local qx = `qn'
		}
		else {
			if "`minblocks'" != "" local qn = real(word("`minblocks'", min(`m', `: word count `minblocks'')))
			if "`maxblocks'" != "" local qx = real(word("`maxblocks'", min(`m', `: word count `maxblocks'')))
		}
		if `qn' < 1 | `qx' < `qn' | `qn' >= . | `qx' >= . | `qx' > `nn' {
			di as error "the numbers of blocks must be positive integers, minblocks() not above maxblocks(), and not above the number of actors of the mode"
			exit 198
		}
		local qn`m' `qn'
		local qx`m' `qx'
	}
	tempname TAB AL1 AL2 BS1 BS2
	capture noisily mata: (void) SbmDep2Fit(__nwsbm_ycat, `L', `kind', (`qn1', `qx1'), (`qn2', `qx2'), `seed', `restarts', "`TAB'", "__nwsbm_dp", "`AL1'", "`AL2'", "`BS1'", "`BS2'")
	local __rc = _rc
	capture mata: mata drop __nwsbm_ycat __nwsbm_i1b __nwsbm_i2b
	if `__rc' exit `__rc'
	local row 1
	forvalues r = 1/`=rowsof(`TAB')' {
		if `TAB'[`r', 3] > `TAB'[`row', 3] + 1e-9 * abs(`TAB'[`row', 3]) local row `r'
	}
	local Q1 = `TAB'[`row', 1]
	local Q2 = `TAB'[`row', 2]
	local bn1 ""
	local bn2 ""
	forvalues k = 1/`Q1' {
		local bn1 `bn1' a`k'
	}
	forvalues k = 1/`Q2' {
		local bn2 `bn2' b`k'
	}
	matrix colnames `AL1' = `bn1'
	matrix colnames `BS1' = `bn1'
	matrix colnames `AL2' = `bn2'
	matrix colnames `BS2' = `bn2'
	matrix colnames `TAB' = Q1 Q2 ICL J PL H npar
	if `kind' == 0 {
		foreach c in 0 1 2 3 {
			tempname C`c'
			matrix `C`c'' = __nwsbm_dp`c'
			capture matrix drop __nwsbm_dp`c'
			matrix rownames `C`c'' = `bn1'
			matrix colnames `C`c'' = `bn2'
		}
		tempname P1 P2
		matrix `P1' = `C2' + `C3'
		matrix `P2' = `C1' + `C3'
	}
	else {
		forvalues l = 1/`L' {
			tempname P`l'
			matrix `P`l'' = __nwsbm_dp`l'
			capture matrix drop __nwsbm_dp`l'
			matrix rownames `P`l'' = `bn1'
			matrix colnames `P`l'' = `bn2'
		}
		tempname SG
		matrix `SG' = __nwsbm_dpS
		capture matrix drop __nwsbm_dpS
		matrix rownames `SG' = `nets'
		matrix colnames `SG' = `nets'
	}
	mata: sbm_setidx(`netobj'->get_modes())
	ereturn clear
	ereturn scalar N = `n1' + `n2'
	ereturn scalar N1 = `n1'
	ereturn scalar N2 = `n2'
	ereturn scalar Q = `Q1'
	ereturn scalar Q1 = `Q1'
	ereturn scalar Q2 = `Q2'
	ereturn scalar ICL = `TAB'[`row', 3]
	ereturn scalar J = `TAB'[`row', 4]
	ereturn scalar PL = `TAB'[`row', 5]
	ereturn scalar H = `TAB'[`row', 6]
	ereturn scalar npar = `TAB'[`row', 7]
	ereturn scalar directed = 0
	ereturn scalar layers = `L'
	ereturn scalar n_missing = `__nmiss'
	ereturn scalar ncov = 0
	ereturn scalar seed = `seed'
	ereturn scalar restarts = `restarts'
	ereturn local cmd "nwsbm"
	ereturn local estat_cmd "nwsbm_estat"
	ereturn local model "multiplex"
	ereturn local dependent "yes"
	ereturn local layer_models "`model'"
	ereturn local network "`first'"
	ereturn local networks "`nets'"
	ereturn local icltype "blockmodels"
	ereturn local blockvar "no"
	ereturn local commonvar "no"
	ereturn local greedy "no"
	ereturn local degreecorrected "no"
	ereturn local membership "LBM"
	ereturn local bipartite "yes"
	if `kind' == 0 {
		ereturn matrix pi00 = `C0'
		ereturn matrix pi01 = `C1'
		ereturn matrix pi10 = `C2'
		ereturn matrix pi11 = `C3'
		ereturn matrix pi1 = `P1'
		ereturn matrix pi2 = `P2'
	}
	else {
		forvalues l = 1/`L' {
			ereturn matrix pi`l' = `P`l''
		}
		ereturn matrix Sigma = `SG'
	}
	ereturn matrix alpha = `AL1'
	ereturn matrix alpha2 = `AL2'
	ereturn matrix blocksize = `BS1'
	ereturn matrix blocksize2 = `BS2'
	ereturn matrix ICLtable = `TAB'
	if "`generate'" != "" _nwsbm_generate `generate', `replace'
	if "`display'" != "nodisplay" _nwsbm_display_mpdep
end

capture program drop _nwsbm_display_mpdep
program _nwsbm_display_mpdep
	di
	di as text "Dependent multiplex stochastic block model, " as result e(layers) as text " two-mode layers (" as result "`e(networks)'" as text ")"
	di as text "Families: " as result "`e(layer_models)'" as text _col(60) "Actors, mode 1" _col(75) "= " as result %7.0g e(N1)
	di as text _col(60) "Actors, mode 2" _col(75) "= " as result %7.0g e(N2)
	di as text _col(60) "Blocks, mode 1" _col(75) "= " as result %7.0g e(Q)
	di as text _col(60) "Blocks, mode 2" _col(75) "= " as result %7.0g e(Q2)
	di as text _col(60) "ICL" _col(75) "= " as result %7.2f e(ICL)
	tempname T
	matrix `T' = e(ICLtable)
	if rowsof(`T') > 1 {
		di
		di as text "{hline 13}{c TT}{hline 48}"
		di as text %12s "Blocks" " {c |}" %12s "ICL" %12s "J" %12s "PL" %12s "parameters"
		di as text "{hline 13}{c +}{hline 48}"
		forvalues r = 1/`=rowsof(`T')' {
			local mark = cond(`T'[`r', 1] == e(Q) & `T'[`r', 2] == e(Q2), "*", " ")
			di as text %11s "`=`T'[`r', 1]' x `=`T'[`r', 2]'`mark'" " {c |}" as result %12.2f `T'[`r', 3] %12.2f `T'[`r', 4] %12.2f `T'[`r', 5] %12.0f `T'[`r', 7]
		}
		di as text "{hline 13}{c BT}{hline 48}"
		di as text "* selected by the largest ICL"
	}
	di
	di as text "Block sizes, mode 1:"
	matrix list e(blocksize), noheader format(%9.0f)
	di as text "Block sizes, mode 2:"
	matrix list e(blocksize2), noheader format(%9.0f)
	forvalues l = 1/`=e(layers)' {
		di
		di as text "Block parameters of layer `l'" cond("`e(layer_models)'" == "bernoulli bernoulli", " (marginal tie probability)", "") ", mode 1 blocks in rows:"
		matrix list e(pi`l'), noheader format(%9.4f)
	}
	capture confirm matrix e(Sigma)
	if _rc == 0 {
		di
		di as text "Covariance matrix of the layers (the same for all pairs of blocks):"
		matrix list e(Sigma), noheader format(%9.4f)
	}
	else {
		foreach c in 00 01 10 11 {
			di
			di as text "Probability of the tie pattern `c' (layer 1, layer 2), by pair of blocks:"
			matrix list e(pi`c'), noheader format(%9.4f)
		}
	}
end

capture program drop _nwsbm_generate
program _nwsbm_generate
	syntax name(name=stub), [replace]
	local q = e(Q)
	if "`e(membership)'" == "LBM" local q = max(e(Q1), e(Q2))
	local n = e(N)
	capture confirm variable `stub', exact
	if !_rc & "`replace'" == "" {
		di as error "variable {bf:`stub'} already exists; specify {bf:replace}"
		exit 110
	}
	* the labels are written by row position: the rows must be in the node order of the network (an empty data set has
	* no order to restore)
	if _N > 0 _nwrowalign `e(network)'
	* dropping the only variable of a dataset also removes its observations: drop first, then make sure there are n rows
	capture drop `stub'
	forvalues k = 1/`q' {
		capture drop `stub'_p`k'
	}
	qui if _N < `n' {
		set obs `n'
	}
	qui gen double `stub' = .
	label var `stub' "nwsbm block (MAP)"
	forvalues k = 1/`q' {
		qui gen double `stub'_p`k' = .
		label var `stub'_p`k' "nwsbm P(block `k')"
	}
	if "`e(membership)'" == "LBM" {
		capture mata: mata describe __nwsbm_i1
		if _rc {
			di as error "the network information is no longer available; refit before generate()"
			exit 498
		}
		mata: SbmStore("`stub'", 1, __nwsbm_i1, __nwsbm_i2)
	}
	else mata: SbmStore("`stub'", 1)
end

capture program drop _nwsbm_display
program _nwsbm_display
	local q = e(Q)
	local two = ("`e(membership)'" == "LBM")
	local mname "`e(model)'"
	if "`e(degreecorrected)'" == "yes" local mname "`mname', degree corrected"
	di
	di as text "Stochastic block model (" as result "`mname'" as text ", " as result cond(`two', "two-mode", cond(e(directed), "directed", "undirected")) as text ")" ///
		_col(60) "Actors" _col(70) "= " as result %9.0g e(N)
	di as text "Network: " as result "`e(network)'" as text _col(60) "Blocks" _col(70) "= " as result %9.0g `q' cond(`two', " x " + string(e(Q2)), "")
	di as text _col(60) "ICL" _col(70) "= " as result %9.2f e(ICL)
	di as text _col(56) "Lower bound J" _col(70) "= " as result %9.2f e(J)
	if "`e(model)'" == "gaussian" & "`e(blockvar)'" == "yes" di as text _col(54) "Pooled variance" _col(70) "= " as result %9.4g e(sigma2)
	else if "`e(model)'" == "gaussian" di as text _col(60) "Variance" _col(70) "= " as result %9.4g e(sigma2)
	tempname T
	matrix `T' = e(ICLtable)
	local c0 = cond(`two', 3, 2)
	if rowsof(`T') > 1 {
		di
		if `two' {
			di as text "{hline 13}{c TT}{hline 61}"
			di as text %12s "Blocks 1 x 2" " {c |}" %12s "ICL" %12s "J" %12s "PL" %12s "parameters"
			di as text "{hline 13}{c +}{hline 61}"
		}
		else {
			di as text "{hline 13}{c TT}{hline 48}"
			di as text %12s "Blocks" " {c |}" %12s "ICL" %12s "J" %12s "PL" %12s "parameters"
			di as text "{hline 13}{c +}{hline 48}"
		}
		forvalues r = 1/`=rowsof(`T')' {
			local sel = (`T'[`r', 1] == `q') & (`two' == 0 | `T'[`r', 2] == e(Q2))
			local mark = cond(`sel', "*", " ")
			local lab = cond(`two', string(`T'[`r', 1]) + " x " + string(`T'[`r', 2]), string(`T'[`r', 1]))
			di as text %11s "`lab'" "`mark' {c |}" as result %12.2f `T'[`r', `c0'] %12.2f `T'[`r', `c0' + 1] %12.2f `T'[`r', `c0' + 2] %12.0f `T'[`r', `c0' + 4]
		}
		di as text "{hline 13}{c BT}{hline 48}" cond(`two', "{hline 13}", "")
		di as text "* selected by the largest ICL"
	}
	di
	di as text "Block sizes" cond(`two', " (mode 1):", ":")
	matrix list e(blocksize), noheader format(%9.0f)
	if `two' {
		di as text "Block sizes (mode 2):"
		matrix list e(blocksize2), noheader format(%9.0f)
	}
	di as text "Block proportions" cond(`two', " (mode 1):", ":")
	matrix list e(alpha), noheader format(%9.4f)
	if `two' {
		di as text "Block proportions (mode 2):"
		matrix list e(alpha2), noheader format(%9.4f)
	}
	if "`e(model)'" == "bernoulli" local what "Block connectivity, tie probability"
	else if "`e(model)'" == "zigaussian" local what "Block connectivity, mean of the Gaussian part (the structural-zero probabilities are in e(zeroprob))"
	else if "`e(model)'" == "zipoisson" local what "Block connectivity, rate of the Poisson part (the structural-zero probabilities are in e(zeroprob))"
	else if "`e(model)'" == "poisson" local what "Block connectivity, expected tie value"
	else local what "Block means, expected tie value"
	if e(ncov) > 0 local what "`what' (all covariates 0)"
	di as text "`what', from the row block to the column block:"
	matrix list e(pi), noheader format(%9.4f)
	if "`e(nodecovariates)'`e(nodecovariates2)'" != "" | e(npc) < . | e(npc2) < . {
		di
		if e(npc) < . {
			di as text "Block membership regression (multinomial logit, coefficients relative to the last block), " cond(`two', "mode 1", "all actors") ":"
			matrix list e(nodecov), noheader format(%9.4f)
		}
		if e(npc2) < . {
			di as text "Block membership regression (multinomial logit, coefficients relative to the last block), mode 2:"
			matrix list e(nodecov2), noheader format(%9.4f)
		}
		di
	}
	if inlist("`e(model)'", "zipoisson", "zigaussian") {
		di as text "Probability of a structural zero, from the row block to the column block:"
		matrix list e(zeroprob), noheader format(%9.4f)
	}
	if "`e(blockvar)'" == "yes" {
		di as text "Block variances, from the row block to the column block:"
		matrix list e(sigma2_block), noheader format(%9.4f)
	}
	if e(ncov) > 0 {
		local lk = cond("`e(model)'" == "bernoulli", "logit", cond("`e(model)'" == "poisson", "log", "identity"))
		di
		di as text "Covariate coefficients (`lk' scale):"
		di as text "{hline 13}{c TT}{hline 63}"
		di as text %12s "" " {c |}" %12s "Coef." %12s "Std. err." %9s "z" %10s "P>|z|" %20s "[95% conf. interval]"
		di as text "{hline 13}{c +}{hline 63}"
		tempname B SE
		matrix `B' = e(beta)
		matrix `SE' = e(se_beta)
		local cn : colnames `B'
		local j = 0
		foreach c of local cn {
			local ++j
			local b = `B'[1, `j']
			local se = `SE'[1, `j']
			if `se' < . {
				local z = `b' / `se'
				di as text %12s abbrev("`c'", 12) " {c |}" as result %12.5f `b' %12.5f `se' %9.2f `z' %10.3f 2 * normal(-abs(`z')) %10.5f `b' - invnormal(0.975) * `se' %10.5f `b' + invnormal(0.975) * `se'
			}
			else di as text %12s abbrev("`c'", 12) " {c |}" as result %12.5f `b' as text %12s "."
		}
		di as text "{hline 13}{c BT}{hline 63}"
		di as text "{p 0 0 2}Standard errors are conditional on the estimated block memberships (they do not reflect the uncertainty about the blocks).{p_end}"
	}
end

capture program drop _nwsbm_collect
program _nwsbm_collect, rclass
	syntax, KIND(integer) DIR(integer) NODES(integer) [COVariates(string) ABSDiff(string) SAMe(string) SIGNeddiff(string)]
	local names
	local p = 0
	foreach c of local covariates {
		_nwsbm_addcov `c', type(net) kind(`kind') dir(`dir') nodes(`nodes')
		local names `names' `c'
		local ++p
	}
	foreach t in absdiff same signeddiff {
		if "``t''" == "" continue
		unab vl : ``t''
		foreach v of local vl {
			_nwsbm_addcov `v', type(`t') kind(`kind') dir(`dir') nodes(`nodes')
			local pre = cond("`t'" == "absdiff", "abs", cond("`t'" == "same", "same", "diff"))
			local names `names' `pre'_`v'
			local ++p
		}
	}
	if `p' > 32 {
		di as error "at most 32 covariates"
		error 198
	}
	return scalar p = `p'
	return local names "`names'"
end

capture program drop _nwsbm_addcov
program _nwsbm_addcov
	syntax anything(name=spec), TYPE(string) KIND(integer) DIR(integer) NODES(integer)
	if "`type'" == "net" {
		_nwsyntax `spec', max(1) other(cov)
		if ("`covis2mode'" == "true") != `kind' | `covnodes' != `nodes' {
			di as error "{p 0 0 2}covariate network {bf:`spec'} does not match the network: it must have the same actors" cond(`kind', " and the same two modes", "") " (one-mode: " `nodes' " actors).{p_end}"
			error 198
		}
		if `kind' {
			mata: st_local("__ok", strofreal(sbm_checkmodes(`covnetobj'->get_modes())))
			if `__ok' != 1 {
				di as error "covariate network {bf:`spec'} has a different assignment of the actors to the two modes"
				error 198
			}
			mata: st_local("__rc", strofreal(sbm_pushcov((*(`covnetobj'->get_matrix()))[__nwsbm_i1, __nwsbm_i2], 1, `dir')))
		}
		else mata: st_local("__rc", strofreal(sbm_pushcov(*(`covnetobj'->get_matrix()), 0, `dir')))
	}
	else {
		local ty = cond("`type'" == "absdiff", "abs", cond("`type'" == "same", "same", "diff"))
		mata: st_local("__rc", strofreal(sbm_pushvar("`spec'", "`ty'", `kind', `dir', `nodes')))
	}
	if `__rc' == 1 {
		di as error "covariate {bf:`spec'} has missing values (covariates must be complete)"
		error 416
	}
	if `__rc' == 2 & "`type'" == "net" {
		di as error "covariate network {bf:`spec'} is not symmetric but the network is undirected"
		error 198
	}
	if `__rc' == 2 {
		di as error "variable {bf:`spec'}: the dataset has fewer observations than the network has actors (the node attributes are the rows of the dataset)"
		error 198
	}
	if `__rc' == 3 {
		di as error "{p 0 0 2}covariate {bf:`spec'} is constant over the pairs and cannot be separated from the block parameters.{p_end}"
		error 198
	}
	if `__rc' == 4 {
		di as error "signeddiff() needs a directed network (the signed difference is not symmetric)"
		error 198
	}
	if `__rc' == 5 {
		di as error "variable {bf:`spec'} is a string variable; only same() accepts string variables"
		error 198
	}
end

* multiplex fit: several networks (layers) on the same actors, shared blocks, one block parameter matrix per layer
capture program drop _nwsbm_multiplex
program _nwsbm_multiplex, eclass
	syntax anything(name=nets), [BLOCKs(string) MAXBlocks(string) MINBlocks(string) MODel(string) SEED(string) RESTarts(integer -999) GENerate(string) replace ORDERblocks SELFloops BLOCKVar COMMONvar DEPendent noDISplay]
	_nwsbm_libcheck
	set more off
	* _nwsyntax (core) overwrites the local selfloops with a property of the network, so keep what the user typed
	local userloops = ("`selfloops'" == "selfloops")
	local L : word count `nets'
	if "`model'" == "" {
		forvalues l = 1/`L' {
			local model "`model' bernoulli"
		}
	}
	if `: word count `model'' == 1 {
		local m1 "`model'"
		local model ""
		forvalues l = 1/`L' {
			local model "`model' `m1'"
		}
	}
	if `: word count `model'' != `L' {
		di as error "model() needs one family for all layers or one for each of the `L' networks"
		exit 198
	}
	local mnum ""
	foreach m of local model {
		if !inlist("`m'", "bernoulli", "poisson", "gaussian") {
			di as error "model() must be bernoulli, poisson or gaussian"
			exit 198
		}
		local mnum "`mnum' `=cond("`m'" == "bernoulli", 0, cond("`m'" == "poisson", 1, 2))'"
	}
	local nga = 0
	foreach m of local model {
		if "`m'" == "gaussian" local ++nga
	}
	if "`blockvar'" != "" & `nga' == 0 {
		di as error "blockvar needs at least one layer with model(gaussian)"
		exit 198
	}
	if "`commonvar'" != "" & `nga' != `L' {
		di as error "commonvar needs model(gaussian) for all layers"
		exit 198
	}
	if "`blockvar'" != "" & "`commonvar'" != "" {
		di as error "blockvar and commonvar cannot be combined"
		exit 198
	}
	if "`dependent'" != "" {
		if "`blockvar'`commonvar'" != "" | `userloops' {
			di as error "dependent cannot be combined with blockvar, commonvar or selfloops"
			exit 198
		}
		local nbe 0
		foreach m of local model {
			if "`m'" == "bernoulli" local ++nbe
		}
		if `nga' == `L' local depkind 1
		else if `nbe' == `L' & `L' == 2 local depkind 0
		else if `nbe' == `L' {
			di as error "dependent Bernoulli layers: exactly two layers (as R sbm); with more layers use Gaussian layers"
			exit 198
		}
		else {
			di as error "dependent needs two Bernoulli layers or Gaussian layers only (as R sbm)"
			exit 198
		}
	}
	if "`seed'" == "" local seed 0
	local qmin = 1
	local qmax = 6
	if "`blocks'" != "" {
		local qmin = real("`blocks'")
		local qmax = `qmin'
	}
	else {
		if "`maxblocks'" != "" local qmax = real("`maxblocks'")
		if "`minblocks'" != "" local qmin = real("`minblocks'")
	}
	if `qmin' < 1 | `qmax' < `qmin' | `qmin' >= . | `qmax' >= . {
		di as error "blocks() or maxblocks()/minblocks() must be positive integers"
		exit 198
	}
	if `restarts' == -999 local restarts 10
	local l 0
	local dir0 ""
	foreach net of local nets {
		local ++l
		_nwsyntax `net', max(1)
		if "`is2mode'" == "true" {
			di as error "a multiplex fit takes one-mode networks"
			exit 198
		}
		if `l' == 1 {
			local n0 = `nodes'
			local dir0 "`directed'"
			local first "`net'"
		}
		else if `nodes' != `n0' | "`directed'" != "`dir0'" {
			di as error "all layers must have the same actors and be all directed or all undirected"
			exit 198
		}
		capture mata: mata drop __nwsbm_l`l'
		mata: __nwsbm_l`l' = sbm_ymat(*(`netobj'->get_matrix()), `=("`directed'" == "true")')
		mata: st_local("__bad", strofreal(sbm_checkvalues(__nwsbm_l`l', `: word `l' of `mnum'')))
		if `__bad' == 1 {
			di as error "layer `net': model(poisson) needs non-negative integer ties (counts)"
			exit 198
		}
	}
	if `n0' < 3 {
		di as error "the networks need at least 3 actors"
		exit 198
	}
	local dirn = ("`dir0'" == "true")
	local join ""
	forvalues l = 1/`L' {
		local join "`join'`=cond(`l' > 1, ", ", "")'__nwsbm_l`l'"
	}
	capture mata: mata drop __nwsbm_ycat
	mata: __nwsbm_ycat = (`join')
	forvalues l = 1/`L' {
		capture mata: mata drop __nwsbm_l`l'
	}
	* the diagonal is left out unless selfloops is given
	local loopsflag = `userloops'
	if "`dependent'" != "" {
		_nwsbm_multidep, nets(`nets') n0(`n0') dirn(`dirn') kind(`depkind') qmin(`qmin') qmax(`qmax') seed(`seed') restarts(`restarts') generate(`generate') `replace' models(`model') `display'
		exit
	}
	local models_mat ""
	tempname TAB AL BS
	capture noisily mata: (void) SbmMultiFit(__nwsbm_ycat, `dirn', `loopsflag', `=("`blockvar'" != "")', `=("`commonvar'" != "")', (`=subinstr(trim("`mnum'"), " ", ",", .)'), `qmin', `qmax', `seed', `restarts', "`TAB'", "__nwsbm_pi", "`AL'", "`BS'")
	local __rc = _rc
	capture mata: mata drop __nwsbm_ycat
	if `__rc' exit `__rc'
	local q = rowsof(`TAB')
	* the selected row: largest ICL
	local row 1
	forvalues r = 1/`q' {
		if `TAB'[`r', 2] > `TAB'[`row', 2] + 1e-9 * abs(`TAB'[`row', 2]) local row `r'
	}
	local Qsel = `TAB'[`row', 1]
	tempname S2
	matrix `S2' = __nwsbm_pis2
	capture matrix drop __nwsbm_pis2
	local Sb ""
	if "`blockvar'" != "" {
		forvalues l = 1/`L' {
			tempname Sb`l'
			capture matrix `Sb`l'' = __nwsbm_pisb`l'
			capture matrix drop __nwsbm_pisb`l'
		}
	}
	forvalues l = 1/`L' {
		tempname P`l'
		matrix `P`l'' = __nwsbm_pi`l'
		capture matrix drop __nwsbm_pi`l'
		local bn ""
		forvalues k = 1/`Qsel' {
			local bn `bn' b`k'
		}
		matrix rownames `P`l'' = `bn'
		matrix colnames `P`l'' = `bn'
	}
	local bn ""
	forvalues k = 1/`Qsel' {
		local bn `bn' b`k'
	}
	matrix colnames `AL' = `bn'
	matrix colnames `BS' = `bn'
	matrix colnames `TAB' = Q ICL J PL H npar
	ereturn clear
	ereturn scalar N = `n0'
	ereturn scalar Q = `Qsel'
	ereturn scalar ICL = `TAB'[`row', 2]
	ereturn scalar J = `TAB'[`row', 3]
	ereturn scalar PL = `TAB'[`row', 4]
	ereturn scalar H = `TAB'[`row', 5]
	ereturn scalar npar = `TAB'[`row', 6]
	ereturn scalar directed = `dirn'
	ereturn scalar layers = `L'
	ereturn scalar n_missing = 0
	ereturn scalar ncov = 0
	ereturn scalar seed = `seed'
	ereturn scalar restarts = `restarts'
	ereturn local cmd "nwsbm"
	ereturn local estat_cmd "nwsbm_estat"
	ereturn local model "multiplex"
	ereturn local layer_models "`model'"
	ereturn local network "`first'"
	ereturn local networks "`nets'"
	ereturn local icltype "blockmodels"
	ereturn local blockvar = cond("`blockvar'" != "", "yes", "no")
	ereturn local commonvar = cond("`commonvar'" != "", "yes", "no")
	ereturn local greedy "no"
	ereturn local degreecorrected "no"
	ereturn local membership = cond(`dirn', "SBM", "SBM_sym")
	forvalues l = 1/`L' {
		ereturn matrix pi`l' = `P`l''
		if "`blockvar'" != "" {
			matrix rownames `Sb`l'' = `bn'
			matrix colnames `Sb`l'' = `bn'
			ereturn matrix sigma2_`l' = `Sb`l''
		}
	}
	ereturn matrix sigma2 = `S2'
	ereturn matrix alpha = `AL'
	ereturn matrix blocksize = `BS'
	ereturn matrix ICLtable = `TAB'
	if "`generate'" != "" _nwsbm_generate `generate', `replace'
	if "`display'" != "nodisplay" _nwsbm_display_multi
end

* dependent multiplex fit (R sbm estimateMultiplexSBM(dependent = TRUE)): two Bernoulli layers with four joint categories, or Gaussian layers with one covariance matrix
capture program drop _nwsbm_multidep
program _nwsbm_multidep, eclass
	syntax, NETS(string) N0(integer) DIRN(integer) KIND(integer) QMIN(integer) QMAX(integer) SEED(string) RESTarts(integer) [GENerate(string) replace MODELs(string) noDISplay]
	local L : word count `nets'
	local first : word 1 of `nets'
	mata: st_local("__nmiss", strofreal(sum(__nwsbm_ycat :>= .)))
	tempname TAB AL BS
	capture noisily mata: (void) SbmMultiDepFit(__nwsbm_ycat, `dirn', `kind', `qmin', `qmax', `seed', `restarts', "`TAB'", "__nwsbm_dp", "`AL'", "`BS'")
	local __rc = _rc
	capture mata: mata drop __nwsbm_ycat
	if `__rc' exit `__rc'
	local q = rowsof(`TAB')
	local row 1
	forvalues r = 1/`q' {
		if `TAB'[`r', 2] > `TAB'[`row', 2] + 1e-9 * abs(`TAB'[`row', 2]) local row `r'
	}
	local Qsel = `TAB'[`row', 1]
	local bn ""
	forvalues k = 1/`Qsel' {
		local bn `bn' b`k'
	}
	matrix colnames `AL' = `bn'
	matrix colnames `BS' = `bn'
	matrix colnames `TAB' = Q ICL J PL H npar
	if `kind' == 0 {
		foreach c in 0 1 2 3 {
			local nm = cond(`c' == 0, "00", cond(`c' == 1, "01", cond(`c' == 2, "10", "11")))
			tempname C`c'
			matrix `C`c'' = __nwsbm_dp`c'
			capture matrix drop __nwsbm_dp`c'
			matrix rownames `C`c'' = `bn'
			matrix colnames `C`c'' = `bn'
		}
		* marginal tie probabilities of the two layers
		tempname P1 P2
		matrix `P1' = `C2' + `C3'
		matrix `P2' = `C1' + `C3'
	}
	else {
		forvalues l = 1/`L' {
			tempname P`l'
			matrix `P`l'' = __nwsbm_dp`l'
			capture matrix drop __nwsbm_dp`l'
			matrix rownames `P`l'' = `bn'
			matrix colnames `P`l'' = `bn'
		}
		tempname SG
		matrix `SG' = __nwsbm_dpS
		capture matrix drop __nwsbm_dpS
		matrix rownames `SG' = `nets'
		matrix colnames `SG' = `nets'
	}
	ereturn clear
	ereturn scalar N = `n0'
	ereturn scalar Q = `Qsel'
	ereturn scalar ICL = `TAB'[`row', 2]
	ereturn scalar J = `TAB'[`row', 3]
	ereturn scalar PL = `TAB'[`row', 4]
	ereturn scalar H = `TAB'[`row', 5]
	ereturn scalar npar = `TAB'[`row', 6]
	ereturn scalar directed = `dirn'
	ereturn scalar layers = `L'
	ereturn scalar n_missing = `__nmiss' / cond(`dirn', 1, 2)
	ereturn scalar ncov = 0
	ereturn scalar seed = `seed'
	ereturn scalar restarts = `restarts'
	ereturn local cmd "nwsbm"
	ereturn local estat_cmd "nwsbm_estat"
	ereturn local model "multiplex"
	ereturn local dependent "yes"
	ereturn local layer_models "`models'"
	ereturn local network "`first'"
	ereturn local networks "`nets'"
	ereturn local icltype "blockmodels"
	ereturn local blockvar "no"
	ereturn local commonvar "no"
	ereturn local greedy "no"
	ereturn local degreecorrected "no"
	ereturn local membership = cond(`dirn', "SBM", "SBM_sym")
	if `kind' == 0 {
		ereturn matrix pi00 = `C0'
		ereturn matrix pi01 = `C1'
		ereturn matrix pi10 = `C2'
		ereturn matrix pi11 = `C3'
		ereturn matrix pi1 = `P1'
		ereturn matrix pi2 = `P2'
	}
	else {
		forvalues l = 1/`L' {
			ereturn matrix pi`l' = `P`l''
		}
		ereturn matrix Sigma = `SG'
	}
	ereturn matrix alpha = `AL'
	ereturn matrix blocksize = `BS'
	ereturn matrix ICLtable = `TAB'
	if "`generate'" != "" _nwsbm_generate `generate', `replace'
	if "`display'" != "nodisplay" _nwsbm_display_multi
end

capture program drop _nwsbm_display_multi
program _nwsbm_display_multi
	di
	di as text "Multiplex stochastic block model, " as result e(layers) as text " layers (" as result "`e(networks)'" as text "), " as result cond(e(directed), "directed", "undirected")
	di as text "Families: " as result "`e(layer_models)'" as text _col(60) "Actors" _col(70) "= " as result %9.0g e(N)
	if "`e(dependent)'" == "yes" di as text "Layers dependent given the blocks" as text _col(60) "Missing ties" _col(70) "= " as result %9.0g e(n_missing) as text cond(e(n_missing) > 0, " (counted as 0)", "")
	if "`e(blockvar)'" == "yes" di as text "Gaussian variance: one for every pair of blocks and layer"
	// a copy of e(sigma2): under a caller of version 15 or older el(e(sigma2), 1, 1) stops with r(509)
	if "`e(commonvar)'" == "yes" {
		tempname __nwsbm_s2
		matrix `__nwsbm_s2' = e(sigma2)
		di as text "Gaussian variance: one for all layers" as text _col(60) "Variance" _col(70) "= " as result %9.4g el(`__nwsbm_s2', 1, 1)
	}
	di as text _col(60) "Blocks" _col(70) "= " as result %9.0g e(Q)
	di as text _col(60) "ICL" _col(70) "= " as result %9.2f e(ICL)
	di as text _col(56) "Lower bound J" _col(70) "= " as result %9.2f e(J)
	tempname T
	matrix `T' = e(ICLtable)
	if rowsof(`T') > 1 {
		di
		di as text "{hline 13}{c TT}{hline 48}"
		di as text %12s "Blocks" " {c |}" %12s "ICL" %12s "J" %12s "PL" %12s "parameters"
		di as text "{hline 13}{c +}{hline 48}"
		forvalues r = 1/`=rowsof(`T')' {
			local mark = cond(`T'[`r', 1] == e(Q), "*", " ")
			di as text %11s "`=`T'[`r', 1]'`mark'" " {c |}" as result %12.2f `T'[`r', 2] %12.2f `T'[`r', 3] %12.2f `T'[`r', 4] %12.0f `T'[`r', 6]
		}
		di as text "{hline 13}{c BT}{hline 48}"
		di as text "* selected by the largest ICL"
	}
	di
	di as text "Block sizes:"
	matrix list e(blocksize), noheader format(%9.0f)
	forvalues l = 1/`=e(layers)' {
		di
		di as text "Block parameters of layer `l'" cond("`e(dependent)'" == "yes" & "`e(layer_models)'" == "bernoulli bernoulli", " (marginal tie probability)", "") ":"
		matrix list e(pi`l'), noheader format(%9.4f)
	}
	if "`e(dependent)'" == "yes" {
		capture confirm matrix e(Sigma)
		if _rc == 0 {
			di
			di as text "Covariance matrix of the layers (the same for all pairs of blocks):"
			matrix list e(Sigma), noheader format(%9.4f)
		}
		else {
			foreach c in 00 01 10 11 {
				di
				di as text "Probability of the tie pattern `c' (layer 1, layer 2), by pair of blocks:"
				matrix list e(pi`c'), noheader format(%9.4f)
			}
		}
	}
end

* dynamic block model: waves of one binary network on the same actors, actors move between blocks as a Markov chain
capture program drop _nwsbm_dynamic
program _nwsbm_dynamic, eclass
	syntax anything(name=nets), [BLOCKs(string) MAXBlocks(string) MINBlocks(string) SEED(string) RESTarts(integer -999) GENerate(string) replace FIXEDparam noDISplay]
	_nwsbm_libcheck
	set more off
	local T : word count `nets'
	if "`seed'" == "" local seed 0
	local qmin = 2
	local qmax = 4
	if "`blocks'" != "" {
		local qmin = real("`blocks'")
		local qmax = `qmin'
	}
	else {
		if "`maxblocks'" != "" local qmax = real("`maxblocks'")
		if "`minblocks'" != "" local qmin = real("`minblocks'")
	}
	if `qmin' < 1 | `qmax' < `qmin' | `qmin' >= . | `qmax' >= . {
		di as error "blocks() or maxblocks()/minblocks() must be positive integers"
		exit 198
	}
	if `restarts' == -999 local restarts 25
	local t 0
	foreach net of local nets {
		local ++t
		_nwsyntax `net', max(1)
		if "`is2mode'" == "true" {
			di as error "a dynamic fit takes one-mode networks"
			exit 198
		}
		if `t' == 1 {
			local n0 = `nodes'
			local dir0 "`directed'"
			local first "`net'"
		}
		else if `nodes' != `n0' | "`directed'" != "`dir0'" {
			di as error "all waves must have the same actors and be all directed or all undirected"
			exit 198
		}
		capture mata: mata drop __nwsbm_l`t'
		mata: __nwsbm_l`t' = sbm_ymat(*(`netobj'->get_matrix()), `=("`directed'" == "true")')
	}
	if `n0' < 3 {
		di as error "the networks need at least 3 actors"
		exit 198
	}
	local dirn = ("`dir0'" == "true")
	local join ""
	forvalues l = 1/`T' {
		local join "`join'`=cond(`l' > 1, ", ", "")'__nwsbm_l`l'"
	}
	capture mata: mata drop __nwsbm_ycat
	mata: __nwsbm_ycat = (`join')
	forvalues l = 1/`T' {
		capture mata: mata drop __nwsbm_l`l'
	}
	tempname TAB TR AL
	capture noisily mata: (void) SbmDynFit(__nwsbm_ycat, `dirn', `T', `qmin', `qmax', `seed', `restarts', `=("`fixedparam'" != "")', "`TAB'", "`TR'", "`AL'", "__nwsbm_beta")
	local __rc = _rc
	capture mata: mata drop __nwsbm_ycat
	if `__rc' exit `__rc'
	local row 1
	forvalues r = 1/`=rowsof(`TAB')' {
		if `TAB'[`r', 2] > `TAB'[`row', 2] + 1e-9 * abs(`TAB'[`row', 2]) local row `r'
	}
	local Qsel = `TAB'[`row', 1]
	local bn ""
	forvalues k = 1/`Qsel' {
		local bn `bn' b`k'
	}
	forvalues t = 1/`T' {
		tempname B`t'
		matrix `B`t'' = __nwsbm_beta`t'
		capture matrix drop __nwsbm_beta`t'
		matrix rownames `B`t'' = `bn'
		matrix colnames `B`t'' = `bn'
	}
	matrix rownames `TR' = `bn'
	matrix colnames `TR' = `bn'
	matrix colnames `AL' = `bn'
	matrix colnames `TAB' = Q ICL loglik J iter
	ereturn clear
	ereturn scalar N = `n0'
	ereturn scalar Q = `Qsel'
	ereturn scalar ICL = `TAB'[`row', 2]
	ereturn scalar ll = `TAB'[`row', 3]
	ereturn scalar waves = `T'
	ereturn scalar directed = `dirn'
	ereturn scalar fixedparam = ("`fixedparam'" != "")
	ereturn scalar seed = `seed'
	ereturn scalar restarts = `restarts'
	ereturn local cmd "nwsbm"
	ereturn local estat_cmd "nwsbm_estat"
	ereturn local model "dynamic"
	ereturn local network "`first'"
	ereturn local networks "`nets'"
	ereturn local icltype "dynsbm"
	ereturn local membership = cond(`dirn', "SBM", "SBM_sym")
	forvalues t = 1/`T' {
		ereturn matrix pi`t' = `B`t''
	}
	ereturn matrix trans = `TR'
	ereturn matrix alpha = `AL'
	ereturn matrix ICLtable = `TAB'
	if "`generate'" != "" _nwsbm_gendyn `generate', `replace'
	if "`display'" != "nodisplay" _nwsbm_display_dyn
end

capture program drop _nwsbm_gendyn
program _nwsbm_gendyn
	syntax name(name=stub), [replace]
	local n = e(N)
	local T = e(waves)
	forvalues t = 1/`T' {
		capture confirm variable `stub'`t', exact
		if !_rc & "`replace'" == "" {
			di as error "variable {bf:`stub'`t'} already exists; specify {bf:replace}"
			exit 110
		}
	}
	if _N > 0 _nwrowalign `e(network)'
	forvalues t = 1/`T' {
		capture drop `stub'`t'
	}
	qui if _N < `n' {
		set obs `n'
	}
	forvalues t = 1/`T' {
		qui gen double `stub'`t' = .
		label var `stub'`t' "nwsbm dynamic block (MAP), wave `t'"
	}
	mata: st_store((1::`n'), st_varindex(("`stub'" :+ strofreal(1..`T'))), __nwsbm_zdyn)
end

capture program drop _nwsbm_display_dyn
program _nwsbm_display_dyn
	di
	di as text "Dynamic stochastic block model, " as result e(waves) as text " waves (" as result "`e(networks)'" as text "), " as result cond(e(directed), "directed", "undirected") as text cond(e(fixedparam), ", constant connectivity", "")
	di as text _col(60) "Actors" _col(70) "= " as result %9.0g e(N)
	di as text _col(60) "Blocks" _col(70) "= " as result %9.0g e(Q)
	di as text _col(60) "ICL" _col(70) "= " as result %9.2f e(ICL)
	di as text _col(52) "Log likelihood" _col(70) "= " as result %9.2f e(ll)
	tempname T
	matrix `T' = e(ICLtable)
	if rowsof(`T') > 1 {
		di
		di as text "{hline 13}{c TT}{hline 36}"
		di as text %12s "Blocks" " {c |}" %12s "ICL" %12s "log lik." %12s "iterations"
		di as text "{hline 13}{c +}{hline 36}"
		forvalues r = 1/`=rowsof(`T')' {
			local mark = cond(`T'[`r', 1] == e(Q), "*", " ")
			di as text %11s "`=`T'[`r', 1]'`mark'" " {c |}" as result %12.2f `T'[`r', 2] %12.2f `T'[`r', 3] %12.0f `T'[`r', 5]
		}
		di as text "{hline 13}{c BT}{hline 36}"
		di as text "* selected by the largest ICL"
	}
	di
	di as text "Transition probabilities between blocks (rows: block at t, columns: block at t+1):"
	matrix list e(trans), noheader format(%9.4f)
	di
	di as text "Block parameters (probability of a tie), wave 1:"
	matrix list e(pi1), noheader format(%9.4f)
end
