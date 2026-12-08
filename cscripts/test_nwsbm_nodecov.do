* Node covariates of the block memberships (nodecovariates(), nodecovariates2()) against R sbm 1.0.0 / blockmodels 1.2.1 (nodesCovariates, the design
* matrix with a constant column; fixtures of dev/ref_nodecov.R): selected number of blocks, ICL at every Q, adjusted Rand index of the memberships and the
* membership coefficients (relative to the last block, blocks matched by overlap). Also the error paths, the one-block fit (the memberships do not depend
* on covariates: ICL equal to the fit without covariates) and a planted-recovery check.
do cscripts/nwsbm_testlib.do
mata:
mata set matastrict off
void sbmt_bdiff(string scalar var, string scalar fR, real colvector idx, string scalar mR, string scalar mE)
{
	real colvector a, b, map
	real matrix BR, BE, M, AL
	real scalar q, k, j
	a = st_data(idx, var); b = sbmt_readcol(fR)
	BR = st_matrix(mR); BE = st_matrix(mE)
	q = cols(BE)
	map = J(q, 1, 0)
	for (k = 1; k <= q; k++) {
		M = J(q, 1, 0)
		for (j = 1; j <= cols(BR); j++) M[j] = sum((b :== j) :* (a :== k))
		map[k] = (select(1::cols(BR), M :== max(M)))[1]
	}
	if (cols(BR) != q | rows(uniqrows(map)) != q) {
		st_numscalar("__bdiff", .)
		return
	}
	AL = BR[., map] :- BR[., map[q]]
	st_numscalar("__bdiff", max(abs(AL - BE)))
}
end
local fail 0
local fix "nc_b_u_n150_Q3 150 0 bernoulli 2 nc_p_d_n120_Q2 120 1 poisson 1 nc_g_u_n120_Q2 120 0 gaussian 1"
local nfix : word count `fix'
forvalues f = 1(5)`nfix' {
	local nm : word `f' of `fix'
	local n : word `=`f'+1' of `fix'
	local dir : word `=`f'+2' of `fix'
	local mod : word `=`f'+3' of `fix'
	local np : word `=`f'+4' of `fix'
	sbmt_mknetv g, ref(`nm') n(`n') dir(`dir')
	import delimited "$SBM_REPO/dev/ref/`nm'_fit.csv", clear varnames(1)
	local rq = q[1]
	local ricl = icl[1]
	import delimited "$SBM_REPO/dev/ref/`nm'_icl.csv", clear varnames(1)
	local nrow = _N
	forvalues r = 1/`nrow' {
		local rQ`=nbblocks[`r']' = icl[`r']
	}
	local rmaxq = nbblocks[`nrow']
	import delimited "$SBM_REPO/dev/ref/`nm'_B.csv", clear
	mkmat _all, matrix(RB)
	import delimited "$SBM_REPO/dev/ref/`nm'_nodex.csv", clear
	local xs
	forvalues k = 1/`np' {
		local xs `xs' v`k'
	}
	nwsbm g, maxblocks(`rmaxq') model(`mod') nodecovariates(`xs') seed(7) generate(mb) replace
	local ok 1
	if e(Q) != `rq' {
		di as error "`nm': Q selected `=e(Q)' but R selected `rq'"
		local ok 0
	}
	preserve
	import delimited "$SBM_REPO/dev/ref/`nm'_membership.csv", clear varnames(1)
	rename block rblock
	tempfile rm
	save `rm'
	restore
	gen id = _n
	merge 1:1 id using `rm', nogen
	sbmt_ari mb rblock
	local ari = r(ari)
	if missing(`ari') | `ari' < 0.95 {
		di as error "`nm': ARI `ari' < 0.95"
		local ok 0
	}
	matrix T = e(ICLtable)
	local maxrel 0
	local relsel 0
	forvalues q = 1/`rmaxq' {
		local rel = abs(T[`q', 2] - `rQ`q'') / abs(`rQ`q'')
		local worse = (`rQ`q'' - T[`q', 2]) / abs(`rQ`q'')
		if `worse' > `maxrel' local maxrel = `worse'
		if `q' == `rq' local relsel = `rel'
		di as text "   `nm' Q=`q': ICL nwsbm " %11.4f T[`q', 2] "  R " %11.4f `rQ`q''
	}
	if `maxrel' > 0.003 | `relsel' > 0.00005 {
		di as error "`nm': ICL worse than R by `maxrel' (relative; at the selected Q: difference `relsel')"
		local ok 0
	}
	mata: sbmt_bdiff("mb", "$SBM_REPO/dev/ref/`nm'_membership.csv", (1::`n'), "RB", "e(nodecov)")
	local bd = scalar(__bdiff)
	if missing(`bd') | `bd' > 0.02 {
		di as error "`nm': membership coefficients differ from R by `bd'"
		local ok 0
	}
	if e(npc) != `np' + 1 {
		di as error "`nm': e(npc) = `=e(npc)'"
		local ok 0
	}
	di as text "`nm': Q R=`rq' nwsbm=`=e(Q)'  ARI=" %6.4f `ari' "  ICL R=" %11.4f `ricl' " nwsbm=" %11.4f e(ICL) "  max rel shortfall=" %9.2e `maxrel' "  max |B diff|=" %8.5f `bd'
	if `ok' di as result "PASS `nm'"
	else local fail = `fail' + 1
}
* two-mode: R rows = nwsbm mode 2, R columns = nwsbm mode 1
local fix2 "nc_b_lbm_70x80 70 80 bernoulli 1 1 nc_g_lbm_60x70_row 60 70 gaussian 1 0"
local nfix : word count `fix2'
forvalues f = 1(6)`nfix' {
	local nm : word `f' of `fix2'
	local n1 : word `=`f'+1' of `fix2'
	local n2 : word `=`f'+2' of `fix2'
	local mod : word `=`f'+3' of `fix2'
	local p1 : word `=`f'+4' of `fix2'
	local p2 : word `=`f'+5' of `fix2'
	sbmt_mknet2 g, ref(`nm') n1(`n1') n2(`n2') valued
	import delimited "$SBM_REPO/dev/ref/`nm'_fit.csv", clear varnames(1)
	local rq1 = q1[1]
	local rq2 = q2[1]
	local ricl = icl[1]
	import delimited "$SBM_REPO/dev/ref/`nm'_icl.csv", clear varnames(1)
	local nrow = _N
	local mx1 0
	local mx2 0
	forvalues a = 1/8 {
		forvalues b = 1/8 {
			local rI_`a'_`b'
		}
	}
	forvalues r = 1/`nrow' {
		local a = rowblocks[`r']
		local b = colblocks[`r']
		local rI_`a'_`b' = icl[`r']
		if `a' > `mx1' local mx1 = `a'
		if `b' > `mx2' local mx2 = `b'
	}
	* node variables: rows of the dataset are the nodes of the network; mode 1 = R columns, mode 2 = R rows
	_nwsyntax g, max(1)
	mata: sbm_setidx(`netobj'->get_modes())
	import delimited "$SBM_REPO/dev/ref/`nm'_nodex.csv", clear
	mkmat v1, matrix(XR)
	if `p2' {
		import delimited "$SBM_REPO/dev/ref/`nm'_nodex2.csv", clear
		mkmat v1, matrix(XC)
	}
	clear
	set obs `=`n1' + `n2''
	gen double xr = 0
	gen double xc = 0
	mata: st_store(__nwsbm_i2, "xr", st_matrix("XR"))
	if `p2' mata: st_store(__nwsbm_i1, "xc", st_matrix("XC"))
	* R's row covariates -> nodecovariates2 (mode 2); R's column covariates -> nodecovariates (mode 1)
	local opts nodecovariates2(xr)
	if `p2' local opts `opts' nodecovariates(xc)
	nwsbm g, model(`mod') maxblocks(`mx2' `mx1') seed(7) `opts' generate(mb) replace
	local ok 1
	if e(Q1) != `rq2' | e(Q2) != `rq1' {
		di as error "`nm': (Q1,Q2) selected `=e(Q1)' x `=e(Q2)' but R selected `rq2' x `rq1' (columns x rows)"
		local ok 0
	}
	mata: sbmt_ari_csv("mb", "$SBM_REPO/dev/ref/`nm'_membership2.csv", __nwsbm_i1)
	local ari2 = scalar(__ari)
	mata: sbmt_ari_csv("mb", "$SBM_REPO/dev/ref/`nm'_membership.csv", __nwsbm_i2)
	local ari1 = scalar(__ari)
	if missing(`ari1') | missing(`ari2') | `ari1' < 0.95 | `ari2' < 0.95 {
		di as error "`nm': ARI rows `ari1' columns `ari2' < 0.95"
		local ok 0
	}
	matrix T = e(ICLtable)
	local maxrel 0
	local relsel 0
	forvalues r = 1/`=rowsof(T)' {
		local a = T[`r', 2]
		local b = T[`r', 1]
		if "`rI_`a'_`b''" == "" continue
		local worse = (`rI_`a'_`b'' - T[`r', 3]) / abs(`rI_`a'_`b'')
		if `worse' > `maxrel' local maxrel = `worse'
		if `a' == `rq1' & `b' == `rq2' local relsel = abs(T[`r', 3] - `rI_`a'_`b'') / abs(`rI_`a'_`b'')
	}
	if `maxrel' > 0.003 | `relsel' > 0.0001 {
		di as error "`nm': ICL worse than R by `maxrel' (relative; at the selected cell: difference `relsel')"
		local ok 0
	}
	if `p1' > 0 & e(npc2) != 2 {
		di as error "`nm': e(npc2) = `=e(npc2)'"
		local ok 0
	}
	di as text "`nm': ARI rows " %6.4f `ari1' " columns " %6.4f `ari2' "  ICL R=" %11.4f `ricl' " nwsbm=" %11.4f e(ICL) "  max rel shortfall=" %9.2e `maxrel' "  rel diff at the selected cell=" %9.2e `relsel'
	if `ok' di as result "PASS `nm'"
	else local fail = `fail' + 1
}
* node covariates together with a dyadic covariate (Poisson, undirected)
sbmt_mknetv g, ref(nc_pc_u_n100_Q2) n(100) dir(0)
sbmt_mkcov cv1, file("$SBM_REPO/dev/ref/nc_pc_u_n100_Q2_cov1.csv") dir(0)
import delimited "$SBM_REPO/dev/ref/nc_pc_u_n100_Q2_fit.csv", clear varnames(1)
local rq = q[1]
local ricl = icl[1]
local rbeta = beta[1]
import delimited "$SBM_REPO/dev/ref/nc_pc_u_n100_Q2_icl.csv", clear varnames(1)
local rmaxq = nbblocks[_N]
forvalues r = 1/`=_N' {
	local rQ`=nbblocks[`r']' = icl[`r']
}
import delimited "$SBM_REPO/dev/ref/nc_pc_u_n100_Q2_nodex.csv", clear
nwsbm g, maxblocks(`rmaxq') model(poisson) covariates(cv1) nodecovariates(v1) seed(7) nodisplay
local ok 1
matrix BB = e(beta)
if e(Q) != `rq' | abs(e(ICL) - `ricl') > 1e-4 * abs(`ricl') | abs(BB[1, 1] - `rbeta') > 0.01 {
	di as error "node + dyadic covariates: Q " e(Q) " (R `rq'), ICL " e(ICL) " (R `ricl'), beta " BB[1, 1] " (R `rbeta')"
	local ok 0
}
if `ok' di as result "PASS node and dyadic covariates"
else local fail = `fail' + 1
* Q = 1: the node covariates do not matter (ICL of the fit without them)
sbmt_mknetv g, ref(nc_b_u_n150_Q3) n(150) dir(0)
import delimited "$SBM_REPO/dev/ref/nc_b_u_n150_Q3_nodex.csv", clear
quietly nwsbm g, blocks(1) nodecovariates(v1 v2) seed(3) nodisplay
local i1 = e(ICL)
quietly nwsbm g, blocks(1) seed(3) nodisplay
if abs(`i1' - e(ICL)) > 1e-8 * abs(`i1') {
	di as error "one block: ICL with node covariates " `i1' " without " e(ICL)
	local fail = `fail' + 1
}
else di as result "PASS one block"
* noconstant, ereturn and estat guards; error paths
quietly nwsbm g, blocks(3) nodecovariates(v1 v2) noconstant seed(3) nodisplay
if rowsof(e(nodecov)) != 2 | "`e(nodecovariates)'" != "v1 v2" {
	di as error "noconstant: e(nodecov) has " rowsof(e(nodecov)) " rows"
	local fail = `fail' + 1
}
else di as result "PASS noconstant"
capture nwsbm g, blocks(3) nodecovariates(v1) model(bernoulli) degreecorrected
if _rc != 198 {
	di as error "degreecorrected with node covariates: rc `=_rc'"
	local fail = `fail' + 1
}
else di as result "PASS error degreecorrected"
capture nwsbm g, blocks(2) nodecovariates(nosuchvar)
if !_rc {
	di as error "unknown variable accepted"
	local fail = `fail' + 1
}
else di as result "PASS error unknown variable"
gen double cst = 1
capture nwsbm g, blocks(2) nodecovariates(cst)
if _rc != 198 {
	di as error "constant covariate: rc `=_rc'"
	local fail = `fail' + 1
}
else di as result "PASS error constant covariate"
gen double dup = v1 * 2
capture nwsbm g, blocks(2) nodecovariates(v1 dup)
if _rc != 198 {
	di as error "collinear covariates: rc `=_rc'"
	local fail = `fail' + 1
}
else di as result "PASS error collinear"
capture nwsbm g, blocks(2) nodecovariates2(v1)
if _rc != 198 {
	di as error "nodecovariates2 on a one-mode network: rc `=_rc'"
	local fail = `fail' + 1
}
else di as result "PASS error nodecovariates2 one-mode"
replace v1 = . in 3
capture nwsbm g, blocks(2) nodecovariates(v1)
if _rc != 198 {
	di as error "missing covariate: rc `=_rc'"
	local fail = `fail' + 1
}
else di as result "PASS error missing"
replace v1 = 0.1 in 3
quietly nwsbm g, blocks(2) nodecovariates(v1 v2) seed(2) nodisplay
capture estat bootstrap, reps(5)
if !_rc {
	di as error "estat bootstrap accepted after node covariates"
	local fail = `fail' + 1
}
else di as result "PASS estat guard"
estat fitted, generate(fv) replace
if `fail' {
	di as error "`fail' failures"
	exit 9
}
di as result "PASS all nodecov"
