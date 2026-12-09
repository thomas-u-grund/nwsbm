* Dependent multiplex of two-mode layers against R sbm estimateMultiplexSBM(dependent = TRUE) on bipartite layers (dev/ref_multidep2.R): at the numbers of blocks
* R selects: ICL, adjusted Rand index of the memberships of both modes, covariance matrix / joint tie probabilities; and nwsbm's grid search finds an ICL not below R's.
* R rows = nwcommands mode 2, R columns = mode 1.
do cscripts/nwsbm_testlib.do
local fail 0
foreach nm in bb gg {
	import delimited "$SBM_REPO/dev/ref/md2_`nm'_fit.csv", clear varnames(1)
	local rqr = qr[1]
	local rqc = qc[1]
	local ricl = icl[1]
	sbmt_mkcov d1, file("$SBM_REPO/dev/ref/md2_`nm'_net1.csv") dir(2)
	sbmt_mkcov d2, file("$SBM_REPO/dev/ref/md2_`nm'_net2.csv") dir(2)
	local mod = cond("`nm'" == "bb", "bernoulli", "gaussian")
	nwsbm d1 d2, model(`mod') dependent blocks(`rqc' `rqr') seed(7) generate(mb) replace nodisplay
	local rel = abs(e(ICL) - `ricl') / abs(`ricl')
	di as text "`nm': ICL " %12.4f e(ICL) "  R " %12.4f `ricl' "  relative difference " %9.2e `rel'
	local ok = (`rel' < 0.0005)
	_nwsyntax d1, max(1)
	mata: sbm_setidx(`netobj'->get_modes())
	mata: sbmt_ari_csv("mb", "$SBM_REPO/dev/ref/md2_`nm'_memcol.csv", __nwsbm_i1)
	local a1 = scalar(__ari)
	mata: sbmt_ari_csv("mb", "$SBM_REPO/dev/ref/md2_`nm'_memrow.csv", __nwsbm_i2)
	local a2 = scalar(__ari)
	di as text "   ARI mode 1 (R columns) " %7.4f `a1' "  mode 2 (R rows) " %7.4f `a2'
	if `a1' < 0.95 | `a2' < 0.95 local ok 0
	if "`nm'" == "gg" {
		import delimited "$SBM_REPO/dev/ref/md2_gg_Sigma.csv", clear
		mkmat v1 v2, matrix(RS)
		matrix SS = e(Sigma)
		local ds = max(abs(SS[1,1] - RS[1,1]), abs(SS[1,2] - RS[1,2]), abs(SS[2,2] - RS[2,2]))
		di as text "   covariance difference " %9.5f `ds'
		if `ds' > 0.005 local ok 0
	}
	nwsbm d1 d2, model(`mod') dependent maxblocks(`=`rqc' + 1' `=`rqr' + 1') seed(7) nodisplay
	if e(ICL) < `ricl' - 0.001 * abs(`ricl') {
		di as error "`nm': search ICL " e(ICL) " below R's " `ricl'
		local ok 0
	}
	if `ok' di as result "PASS `nm'"
	else local ++fail
}
capture nwsbm d1 d2, model(poisson) dependent
if _rc == 0 local ++fail
capture nwsbm d1 d2, model(gaussian) dependent selfloops
if _rc == 0 local ++fail
if `fail' {
	di as error "`fail' failures"
	exit 9
}
di as result "PASS all two-mode dependent multiplex"
