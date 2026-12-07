* Dependent multiplex model (nwsbm net1 net2 ..., dependent) against R sbm 1.0.0 estimateMultiplexSBM(dependent = TRUE) (blockmodels BM_bernoulli_multiplex and
* BM_gaussian_multivariate), fixtures of dev/ref_multidep.R: two Bernoulli layers (undirected, directed) and Gaussian layers (2 layers undirected and directed,
* 3 layers undirected and directed), n = 60 to 90, Q = 2 or 3.
* Per fixture: Q selected equal; ARI of the memberships >= 0.95; ICL at the selected Q within 0.3 percent (relative); ICL at every other Q that R stored not worse
* than R by more than 0.3 percent; block probabilities (Bernoulli: the four joint categories) or block means (Gaussian) within 0.02 after matching the blocks by
* overlap; covariance matrix within 1 percent (relative, every element). Errors and the refusal of estat after the fit.
do cscripts/nwsbm_testlib.do
set linesize 250
mata:
void sbmt_dmap(string scalar vm, string scalar vr, real scalar n)
{
	real matrix M
	real colvector a, b, map
	real scalar q, k, j
	a = st_data(., vm)[1::n]
	b = st_data(., vr)[1::n]
	q = max(a)
	map = J(max(b), 1, 0)
	for (k = 1; k <= max(b); k++) {
		M = J(q, 1, 0)
		for (j = 1; j <= q; j++) M[j] = sum((b :== k) :* (a :== j))
		map[k] = (select(1::q, M :== max(M)))[1]
	}
	st_matrix("__map", map)
}
void sbmt_dcmp(string scalar en, string scalar rn, real scalar rel)
{
	real matrix E, R
	real colvector map
	map = st_matrix("__map")
	E = st_matrix("e(" + en + ")")
	R = st_matrix(rn)
	if (rel) st_numscalar("__d", max(abs(E :/ R :- 1)))
	else st_numscalar("__d", max(abs(E[map, map] - R)))
}
end
local fix "bu 90 0 2 bernoulli bd 80 1 2 bernoulli g2u 80 0 2 gaussian g2d 70 1 2 gaussian g3u 90 0 3 gaussian g3d 60 1 3 gaussian"
local fail 0
local nfix : word count `fix'
forvalues f = 1(5)`nfix' {
	local nm : word `f' of `fix'
	local n : word `=`f'+1' of `fix'
	local dir : word `=`f'+2' of `fix'
	local L : word `=`f'+3' of `fix'
	local mod : word `=`f'+4' of `fix'
	local nets ""
	forvalues l = 1/`L' {
		sbmt_mknetv g`l', ref(md_`nm'_L`l') n(`n') dir(`dir')
		local nets "`nets' g`l'"
	}
	preserve
	import delimited "$SBM_REPO/dev/ref/md_`nm'_fit.csv", clear varnames(1)
	local rq = q[1]
	local ricl = icl[1]
	import delimited "$SBM_REPO/dev/ref/md_`nm'_icl.csv", clear varnames(1)
	local nrow = _N
	local rmax 0
	forvalues r = 1/`nrow' {
		local rQ`=nbblocks[`r']' = icl[`r']
		if nbblocks[`r'] > `rmax' local rmax = nbblocks[`r']
	}
	import delimited "$SBM_REPO/dev/ref/md_`nm'_membership.csv", clear varnames(1)
	rename block rblock
	tempfile rm
	save `rm'
	if "`mod'" == "bernoulli" {
		foreach c in 00 01 10 11 {
			import delimited "$SBM_REPO/dev/ref/md_`nm'_pi`c'.csv", clear varnames(1)
			mkmat _all, matrix(R`c')
		}
	}
	else {
		forvalues l = 1/`L' {
			import delimited "$SBM_REPO/dev/ref/md_`nm'_mu`l'.csv", clear varnames(1)
			mkmat _all, matrix(R`l')
		}
		import delimited "$SBM_REPO/dev/ref/md_`nm'_Sigma.csv", clear varnames(1)
		mkmat _all, matrix(RS)
	}
	restore
	nwsbm `nets', model(`=cond("`mod'" == "bernoulli", "bernoulli bernoulli", "`mod'")') dependent maxblocks(`rmax') seed(7) generate(mb) replace nodisplay
	local ok 1
	if e(Q) != `rq' {
		di as error "`nm': Q `=e(Q)' but R `rq'"
		local ok 0
	}
	capture drop id rblock
	gen id = _n
	merge 1:1 id using `rm', nogen
	sbmt_ari mb rblock
	local ari = r(ari)
	if `ari' < 0.95 local ok 0
	local rel = abs(e(ICL) - `ricl') / abs(`ricl')
	if `rel' > 0.003 local ok 0
	matrix T = e(ICLtable)
	local worst 0
	forvalues q = 1/`rmax' {
		local w = (`rQ`q'' - T[`q', 2]) / abs(`rQ`q'')
		if `w' > `worst' local worst = `w'
	}
	if `worst' > 0.003 local ok 0
	local dmax 0
	local dS 0
	if e(Q) == `rq' {
		mata: sbmt_dmap("mb", "rblock", `n')
		if "`mod'" == "bernoulli" {
			foreach c in 00 01 10 11 {
				mata: sbmt_dcmp("pi`c'", "R`c'", 0)
				if scalar(__d) > `dmax' local dmax = scalar(__d)
			}
		}
		else {
			forvalues l = 1/`L' {
				mata: sbmt_dcmp("pi`l'", "R`l'", 0)
				if scalar(__d) > `dmax' local dmax = scalar(__d)
			}
			* the covariance matrix does not depend on the order of the blocks
			mata: sbmt_dcmp("Sigma", "RS", 1)
			local dS = scalar(__d)
			if `dS' > 0.01 local ok 0
		}
		if `dmax' > 0.02 local ok 0
	}
	di "`nm': `mod' L=`L' n=`n' dir=`dir' Q `=e(Q)' (R `rq'); ARI " %7.4f `ari' "; ICL " %11.3f e(ICL) " R " %11.3f `ricl' " relative " %9.2e `rel' "; worst shortfall over Q " %9.2e `worst' "; max |parameter diff| " %7.4f `dmax' "; Sigma relative " %8.5f `dS'
	if `ok' di as result "PASS `nm'"
	else {
		di as error "FAIL `nm'"
		local fail = `fail' + 1
	}
}
* ---- errors and postestimation
sbmt_mknetv g1, ref(md_g3u_L1) n(90) dir(0)
sbmt_mknetv g2, ref(md_g3u_L2) n(90) dir(0)
sbmt_mknetv g3, ref(md_g3u_L3) n(90) dir(0)
quietly nwsbm g1 g2, model(gaussian) dependent blocks(2) seed(3) nodisplay
if "`e(dependent)'" != "yes" local fail = `fail' + 1
foreach s in "fitted, generate(zz)" "simulate, generate(zz)" "gof" "gof, ppc" "bootstrap" {
	capture estat `s'
	if _rc != 198 {
		di as error "estat `s' after a dependent fit: r(" _rc ")"
		local fail = `fail' + 1
	}
}
quietly estat icl
capture nwsbm g1 g2 g3, model(bernoulli) dependent blocks(2)
if _rc != 198 local fail = `fail' + 1
capture nwsbm g1 g2, model(gaussian poisson) dependent blocks(2)
if _rc != 198 local fail = `fail' + 1
capture nwsbm g1 g2, model(bernoulli gaussian) dependent blocks(2)
if _rc != 198 local fail = `fail' + 1
capture nwsbm g1 g2, model(gaussian) dependent blockvar blocks(2)
if _rc != 198 local fail = `fail' + 1
capture nwsbm g1 g2, model(gaussian) dependent selfloops blocks(2)
if _rc != 198 local fail = `fail' + 1
capture nwsbm g1, model(gaussian) dependent blocks(2)
if _rc != 198 local fail = `fail' + 1
* nearly singular covariance: two identical layers must not crash and give finite values
quietly nwsbm g1 g1, model(gaussian) dependent blocks(2) seed(3) nodisplay
if missing(e(ICL)) local fail = `fail' + 1
if `fail' == 0 di as result "PASS dependent multiplex agrees with R sbm"
else {
	di as error "FAIL: `fail' checks failed"
	exit 9
}
