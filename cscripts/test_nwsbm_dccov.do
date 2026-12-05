* Degree-corrected Poisson block model with covariates (no counterpart in R; dev/ref_dccov.R): (1) one block: the coefficient and the maximal log likelihood equal an independent glm with
* sender and receiver effects; (2) two planted blocks: the blocks are recovered (ARI >= 0.9), the coefficient is within 0.1 of the glm value, PL(2 blocks) >= PL(1 block) and the
* ICL selects 2 blocks; (3) errors.
do cscripts/nwsbm_testlib.do
local fail 0
foreach spec in "dcc_u_n40 40 0 1" "dcc_u_n90_Q2 90 0 2" "dcc_d_n70_Q2 70 1 2" {
	tokenize `spec'
	local nm `1'
	local n `2'
	local dir `3'
	local rq `4'
	clear
	sbmt_mknetv g, ref(`nm') n(`n') dir(`dir')
	sbmt_mkcov x1, file("$SBM_REPO/dev/ref/`nm'_cov1.csv") dir(`dir')
	preserve
	import delimited "$SBM_REPO/dev/ref/`nm'_glm.csv", clear varnames(1)
	local rb = beta[1]
	local rll = ll[1]
	restore
	quietly nwsbm g, blocks(1) model(poisson) degreecorrected covariates(x1) seed(3)
	local db = abs(e(beta)[1, 1] - `rb')
	local dl = abs(e(PL) - `rll') / abs(`rll')
	local pl1 = e(PL)
	di "`nm' one block: |beta - glm| = " %9.2e `db' ", PL relative difference " %9.2e `dl'
	if `db' > 1e-4 | `dl' > 1e-6 local fail = `fail' + 1
	if `rq' == 2 {
		nwsbm g, maxblocks(4) model(poisson) degreecorrected covariates(x1) seed(3) generate(mb) replace
		preserve
		import delimited "$SBM_REPO/dev/ref/`nm'_truth.csv", clear varnames(1)
		rename block tb
		gen id = _n
		tempfile tr
		save `tr'
		restore
		capture drop id
		gen id = _n
		merge 1:1 id using `tr', nogen
		sbmt_ari mb tb
		local ari = r(ari)
		di "`nm': Q " e(Q) ", ARI " %6.4f `ari' ", beta " %7.4f e(beta)[1, 1] " (glm one block " %7.4f `rb' "), PL " %10.3f e(PL) " against one block " %10.3f `pl1'
		if e(Q) != 2 | `ari' < 0.9 | abs(e(beta)[1, 1] - `rb') > 0.1 | e(PL) < `pl1' local fail = `fail' + 1
	}
}
capture nwsbm g, blocks(2) model(gaussian) degreecorrected covariates(x1)
if _rc != 198 local fail = `fail' + 1
if `fail' == 0 di as result "PASS degree-corrected covariate model"
else {
	di as error "FAIL: `fail' checks"
	exit 9
}
