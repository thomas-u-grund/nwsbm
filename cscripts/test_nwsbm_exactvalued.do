* icl(exact) for the plain Poisson and the Gaussian (common variance) model: the exact ICL of the fitted partition equals the one computed by
* numerical integration in R (dev/ref_exact_valued.R) for the planted partition, which nwsbm recovers on these well separated networks.
do cscripts/nwsbm_testlib.do
preserve
import delimited "$SBM_REPO/dev/ref/exact_valued_ref.csv", clear varnames(1)
local nref = _N
forvalues r = 1/`nref' {
	local nm`r' = name[`r']
	local mod`r' = model[`r']
	local dir`r' = (directed[`r'] == "TRUE")
	local ref`r' = icl_exact[`r']
}
restore
local fail 0
forvalues r = 1/`nref' {
	sbmt_mknetv g, ref(`nm`r'') n(16) dir(`dir`r'')
	nwsbm g, blocks(2) model(`mod`r'') icl(exact) seed(3) generate(mb) replace
	preserve
	import delimited "$SBM_REPO/dev/ref/`nm`r''_truth.csv", clear varnames(1)
	rename truth rtruth
	tempfile tr
	save `tr'
	restore
	capture drop id rtruth
	gen id = _n
	merge 1:1 id using `tr', nogen
	sbmt_ari mb rtruth
	local ari = r(ari)
	local d = abs(e(ICL) - `ref`r'')
	di "`nm`r'': ARI `ari'; exact ICL nwsbm " %12.6f e(ICL) "  numerical integration " %12.6f `ref`r'' "  difference " %9.2e `d'
	if `ari' < 0.999 | `d' > 1e-4 {
		di as error "FAIL `nm`r''"
		local fail = `fail' + 1
	}
	else di as result "PASS `nm`r''"
}
* model selection on the exact ICL for the plain Poisson model: the planted two blocks are selected
sbmt_mknetv g, ref(ex_po_u) n(16) dir(0)
quietly nwsbm g, maxblocks(4) model(poisson) icl(exact) seed(3)
if e(Q) != 2 {
	di as error "FAIL Q selected by the exact ICL: `=e(Q)'"
	local fail = `fail' + 1
}
* errors
capture nwsbm g, model(gaussian) blockvar icl(exact) blocks(2)
if _rc != 198 local fail = `fail' + 1
capture nwsbm g, model(poisson) icl(exact) greedy blocks(2)
if _rc != 198 local fail = `fail' + 1
if `fail' == 0 di as result "PASS exact ICL of the plain Poisson and the Gaussian model"
else {
	di as error "FAIL: `fail' checks failed"
	exit 9
}
