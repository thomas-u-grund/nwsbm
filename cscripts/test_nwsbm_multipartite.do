* Multiplex model with bipartite layers and multipartite model against R sbm 1.0.0 (estimateMultiplexSBM / estimateMultipartiteSBM, GREMLINS), fixtures of
* dev/ref_multipartite.R. R's search over the numbers of blocks (a forward-backward path) can stop at a poor model, so the comparison is made at fixed numbers of
* blocks (R: nbBlocksRange c(Q, Q) = the planted numbers): ICL (relative difference), adjusted Rand index of the memberships of every group, block parameters
* (after matching the blocks); and nwsbm's search over the grid must find an ICL not below R's search. Gaussian layers use blockvar (R: a variance for every
* pair of blocks). R treats the diagonal of a one-mode network as observed zeros: selfloops.
do cscripts/nwsbm_testlib.do
mata:
mata set matastrict off
void sbmt_pimp(string scalar var, string scalar fR, real colvector idx, string scalar mat1, string scalar mat2)
{
}
end
local fail 0
* fixtures: name, groups of the networks (as groups()), families, planted blocks per group (as blocks()), sizes per group, rows x cols of every network
local names "mpb_bp_40x50 mpb_gb_45x40 mpm_3g mpm_dir"
local lbm_mpb_bp_40x50 1
local lbm_mpb_gb_45x40 1
local lbm_mpm_3g 0
local lbm_mpm_dir 0
local grp_mpb_bp_40x50 "r/c r/c"
local grp_mpb_gb_45x40 "r/c r/c"
local grp_mpm_3g "A/B A/C A"
local mod_mpb_bp_40x50 "bernoulli poisson"
local mod_mpb_gb_45x40 "gaussian bernoulli"
local mod_mpm_3g "bernoulli poisson bernoulli"
local grp_mpm_dir "A A/B"
local mod_mpm_dir "poisson gaussian"
local Q_mpm_dir "2 2"
local bv_mpm_dir "blockvar selfloops"
local Q_mpb_bp_40x50 "2 3"
local Q_mpb_gb_45x40 "2 2"
local Q_mpm_3g "2 2 3"
local bv_mpb_bp_40x50 ""
local bv_mpb_gb_45x40 "blockvar"
local bv_mpm_3g "selfloops"
foreach nm of local names {
	local nets ""
	local l 0
	local specs ""
	import delimited "$SBM_REPO/dev/ref/`nm'_spec.csv", clear varnames(1)
	local M = _N
	forvalues l = 1/`M' {
		local rg`l' = rg[`l']
		local cg`l' = cg[`l']
		local dr`l' = dir[`l']
	}
	forvalues l = 1/`M' {
		* two-mode network from the wide matrix (R rows -> nwset mode 2, R columns -> mode 1); one-mode symmetric network
		if "`rg`l''" == "`cg`l''" sbmt_mkcov n`l', file("$SBM_REPO/dev/ref/`nm'_net`l'.csv") dir(`=cond(inlist("`dr`l''", "1", "TRUE", "true"), 1, 0)')
		else sbmt_mkcov n`l', file("$SBM_REPO/dev/ref/`nm'_net`l'.csv") dir(2)
		local nets `nets' n`l'
	}
	import delimited "$SBM_REPO/dev/ref/`nm'_fixfit.csv", clear varnames(1)
	local ricl = icl[1]
	local K : word count `Q_`nm''
	import delimited "$SBM_REPO/dev/ref/`nm'_fit.csv", clear varnames(1)
	local rsearch = icl[1]
	* groups as R labels them (the order of first appearance), the R rows of a bipartite network are mode 2 of nwsbm: swap the labels of two-mode networks
	local g2 ""
	forvalues l = 1/`M' {
		if "`rg`l''" == "`cg`l''" local g2 `g2' `rg`l''
		else local g2 `g2' `cg`l''/`rg`l''
	}
	local blk ""
	local labs ""
	* order of the groups in nwsbm: first appearance in g2
	foreach tok of local g2 {
		local p = strpos("`tok'", "/")
		if `p' {
			local x1 = substr("`tok'", 1, `p' - 1)
			local x2 = substr("`tok'", `p' + 1, .)
		}
		else {
			local x1 "`tok'"
			local x2 ""
		}
		foreach x in `x1' `x2' {
			if "`x'" == "" continue
			if strpos(" `labs' ", " `x' ") == 0 local labs `labs' `x'
		}
	}
	* planted blocks per group in R's group order (names(n)) -> nwsbm's order
	local rorder ""
	forvalues l = 1/`M' {
		foreach x in `rg`l'' `cg`l'' {
			if strpos(" `rorder' ", " `x' ") == 0 local rorder `rorder' `x'
		}
	}
	foreach x of local labs {
		local pos 0
		local j 0
		foreach y of local rorder {
			local ++j
			if "`y'" == "`x'" local pos `j'
		}
		local blk `blk' `: word `pos' of `Q_`nm'''
	}
	if `lbm_`nm'' nwsbm `nets', model(`mod_`nm'') blocks(`blk') seed(7) `bv_`nm'' generate(mb) replace nodisplay
	else nwsbm `nets', model(`mod_`nm'') groups(`g2') blocks(`blk') seed(7) `bv_`nm'' generate(mb) replace nodisplay
	local rel = abs(e(ICL) - `ricl') / abs(`ricl')
	di as text "`nm': ICL nwsbm " %12.4f e(ICL) "  R (fixed Q) " %12.4f `ricl' "  relative difference " %9.2e `rel'
	local ok 1
	if `rel' > 0.0002 {
		di as error "`nm': ICL differs from R at fixed Q by `rel'"
		local ok 0
	}
	* memberships of every group (_nwsyntax overwrites some locals: keep what is needed in names of its own)
	local nlabs "`labs'"
	local nrorder "`rorder'"
	forvalues k = 1/`K' {
		local lab`k' : word `k' of `nlabs'
		local rk`k' 0
		local j 0
		foreach y of local nrorder {
			local ++j
			if "`y'" == "`lab`k''" local rk`k' `j'
		}
	}
	forvalues k = 1/`K' {
		local lab "`lab`k''"
		local rk "`rk`k''"
		if `lbm_`nm'' {
			* LBM-style variables: mode 1 -> mb over mode 1 nodes
			_nwsyntax n1, max(1)
			mata: sbm_setidx(`netobj'->get_modes())
			mata: sbmt_ari_csv("mb", "$SBM_REPO/dev/ref/`nm'_fixmem`rk'.csv", `=cond(`k' == 1, "__nwsbm_i1", "__nwsbm_i2")')
			local ari = scalar(__ari)
		}
		else {
			mata: st_numscalar("__ari", sbmt_ari(st_data((1::`=e(N`k')'), "mb_`lab'"), sbmt_readcol("$SBM_REPO/dev/ref/`nm'_fixmem`rk'.csv")))
			local ari = scalar(__ari)
		}
		if missing(`ari') | `ari' < 0.95 {
			di as error "`nm': group `lab' ARI `ari'"
			local ok 0
		}
		di as text "   group `lab': ARI " %7.4f `ari'
	}
	* search over a grid (blocks up to the planted + 1): not below R's search
	local mx ""
	foreach b of local blk {
		local mx `mx' `=`b' + 1'
	}
	if `lbm_`nm'' nwsbm `nets', model(`mod_`nm'') maxblocks(`mx') seed(7) `bv_`nm'' nodisplay
	else nwsbm `nets', model(`mod_`nm'') groups(`g2') maxblocks(`mx') seed(7) `bv_`nm'' nodisplay
	if e(ICL) < `rsearch' - 0.003 * abs(`rsearch') {
		di as error "`nm': search ICL " e(ICL) " below R's search " `rsearch'
		local ok 0
	}
	di as text "   search: ICL " %12.4f e(ICL) " (R's search " %12.4f `rsearch' ")"
	if `ok' di as result "PASS `nm'"
	else local fail = `fail' + 1
}
* error paths and estat
sbmt_mkcov e1, file("$SBM_REPO/dev/ref/mpb_bp_40x50_net1.csv") dir(2)
sbmt_mkcov e2, file("$SBM_REPO/dev/ref/mpb_bp_40x50_net2.csv") dir(2)
sbmt_mkcov e3, file("$SBM_REPO/dev/ref/mpm_3g_net3.csv") dir(0)
foreach c in "e1 e2, model(bernoulli)  groups(a/b)" "e1 e2, groups(a/a a/b)" "e1 e2, groups(a/b a/b) degreecorrected" "e1 e2, model(gaussian poisson bernoulli)" "e1 e2, blocks(2 2 2)" "e1 e3, groups(a/b a)" "e1, groups(a/b)" "e1 e2, model(multinomial)" "e1 e2, groups(a/b a/b) blocks(2) maxblocks(3)" "e1 e2, blocks(100)" {
	capture nwsbm `c'
	if _rc == 0 {
		di as error "no error for: nwsbm `c'"
		local fail = `fail' + 1
	}
}
quietly nwsbm e1 e2, blocks(2) seed(3)
capture estat gof
if _rc == 0 {
	di as error "estat gof after a multipartite fit"
	local fail = `fail' + 1
}
estat icl
estat blocks
if `fail' {
	di as error "`fail' failures"
	exit 9
}
di as result "PASS all multipartite"
