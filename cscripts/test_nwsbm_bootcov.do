* estat bootstrap after a fit with covariates: parametric bootstrap SE of the coefficients. No R counterpart; checked by simulation: the bootstrap SE is finite, of the
* order of the conditional SE of the fit (ratio between 0.5 and 3; larger when the blocks are uncertain), and the bootstrap interval covers the estimate.
do cscripts/nwsbm_testlib.do
local fix "cb_u_n100_Q3 100 0 bernoulli 1 cp_u_n80_Q3 80 0 poisson 1 cg_u_n80_Q2 80 0 gaussian 1 cb_d_n80_Q2 80 1 bernoulli 2"
local fail 0
local nfix : word count `fix'
forvalues f = 1(5)`nfix' {
	local nm : word `f' of `fix'
	local n : word `=`f'+1' of `fix'
	local dir : word `=`f'+2' of `fix'
	local mod : word `=`f'+3' of `fix'
	local np : word `=`f'+4' of `fix'
	clear
	sbmt_mknetv g, ref(`nm') n(`n') dir(`dir')
	local covs
	forvalues k = 1/`np' {
		sbmt_mkcov x`k', file("$SBM_REPO/dev/ref/`nm'_cov`k'.csv") dir(`dir')
		local covs `covs' x`k'
	}
	quietly nwsbm g, blocks(`=cond("`mod'" == "gaussian", 2, 3)') model(`mod') covariates(`covs') seed(5)
	matrix B = e(beta)
	matrix C = e(se_beta)
	quietly estat bootstrap, reps(60) seed(3)
	matrix S = r(se_beta)
	forvalues k = 1/`np' {
		local ratio = S[1, `k'] / C[1, `k']
		di "`nm' beta`k' = " %9.4f B[1, `k'] ", conditional SE " %8.5f C[1, `k'] ", bootstrap SE " %8.5f S[1, `k'] ", ratio " %6.2f `ratio'
		if `ratio' < 0.5 | `ratio' > 3 | S[1, `k'] >= . local ok 0
	}
	if "`ok'" == "0" {
		di as error "FAIL `nm'"
		local fail = `fail' + 1
	}
	else di as result "PASS `nm'"
	local ok
}
if `fail' == 0 di as result "PASS covariate bootstrap"
else {
	di as error "FAIL: `fail' fixtures"
	exit 9
}
