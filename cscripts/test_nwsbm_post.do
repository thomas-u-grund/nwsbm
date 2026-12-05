* estat fitted, estat simulate and estat gof: fitted values equal R sbm predict() (dev/ref_pred.R), simulation and goodness of fit behave, errors.
do cscripts/nwsbm_testlib.do
local fix "pp_u_n60_Q3 60 0 bernoulli pp_d_n100_Q3 100 1 bernoulli po_u_n100_Q3 100 0 poisson ga_u_n100_Q3 100 0 gaussian ga_d_n100_Q2 100 1 gaussian"
local fail 0
local nfix : word count `fix'
forvalues f = 1(4)`nfix' {
	local nm : word `f' of `fix'
	local n : word `=`f'+1' of `fix'
	local dir : word `=`f'+2' of `fix'
	local mod : word `=`f'+3' of `fix'
	if "`mod'" == "bernoulli" sbmt_mknet g, ref(`nm') n(`n') dir(`dir')
	else sbmt_mknetv g, ref(`nm') n(`n') dir(`dir')
	preserve
	import delimited "$SBM_REPO/dev/ref/`nm'_fit.csv", clear varnames(1)
	local rq = q[1]
	restore
	quietly nwsbm g, maxblocks(`=`rq'+1') model(`mod') seed(7)
	estat fitted, generate(fp) replace
	nwtomata fp, mat(FP)
	preserve
	import delimited "$SBM_REPO/dev/ref/`nm'_pred.csv", clear varnames(1)
	mkmat _all, matrix(RP)
	restore
	mata: st_numscalar("__d", max(abs(FP - st_matrix("RP")))); st_numscalar("__m", mean(vec(abs(FP - st_matrix("RP")))))
	di "`nm': Q nwsbm `=e(Q)' R `rq'; max abs difference to R predict() " %9.5f scalar(__d) "; mean " %9.6f scalar(__m)
	local ok 1
	if e(Q) != `rq' local ok 0
	if scalar(__m) > 0.005 | scalar(__d) > 0.05 local ok 0
	* simulation: right size and symmetry; the mean of many draws is close to the fitted mean
	estat simulate, generate(sm) nsim(30) seed(11) replace
	nwtomata sm_1, mat(S1)
	mata: st_numscalar("__asym", sum(abs(S1 - S1'))); st_numscalar("__dg", sum(abs(diagonal(S1))))
	if scalar(__dg) != 0 local ok 0
	if !`dir' & scalar(__asym) != 0 local ok 0
	* gof
	estat gof, nsim(40) seed(5)
	matrix G = r(gof)
	if G[1, 6] <= 0 | G[1, 6] > 1 local ok 0
	if `ok' di as result "PASS `nm'"
	else {
		di as error "FAIL `nm'"
		local fail = `fail' + 1
	}
	nwdrop sm_*
	nwdrop fp
}
* simulated Bernoulli networks: mean density across 200 draws close to the mean fitted value
sbmt_mknet g, ref(pp_u_n60_Q3) n(60) dir(0)
quietly nwsbm g, blocks(2) seed(7)
quietly estat fitted, generate(fp) replace
local mf = r(mean)
estat simulate, generate(sm) nsim(200) seed(3) replace mapmembers
local tot 0
forvalues s = 1/200 {
	quietly nwsummarize sm_`s'
	local tot = `tot' + r(density)
}
local dm = `tot' / 200
di "mean fitted `mf'; mean simulated density `dm'"
if abs(`dm' - `mf') > 0.01 {
	di as error "FAIL simulated density"
	local fail = `fail' + 1
}
else di as result "PASS simulated density"
* errors
capture noisily estat simulate, generate(sm) nsim(0)
if _rc != 198 local fail = `fail' + 1
capture estat fitted
if _rc == 0 local fail = `fail' + 1
if `fail' == 0 di as result "PASS all post-estimation checks"
else {
	di as error "FAIL: `fail' checks failed"
	exit 9
}
