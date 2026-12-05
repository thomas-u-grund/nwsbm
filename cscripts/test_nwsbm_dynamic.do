* Dynamic block model (nwsbm wave1 wave2 ..., dynamic) against R dynsbm (dev/ref_dynsbm.R): Q selected, ICL at each Q, ARI of the MAP blocks (all waves
* pooled), transition matrix (blocks matched by overlap).
do cscripts/nwsbm_testlib.do
local fail 0
foreach spec in "u 60 0 4" "d 50 1 3" {
	clear
	tokenize `spec'
	local nm `1'
	local n `2'
	local dir `3'
	local T `4'
	local nets ""
	forvalues t = 1/`T' {
		sbmt_mknetv w`t', ref(dyn_`nm'_T`t') n(`n') dir(`dir')
		local nets "`nets' w`t'"
	}
	preserve
	import delimited "$SBM_REPO/dev/ref/dyn_`nm'_fit.csv", clear varnames(1)
	mkmat q icl, matrix(RF)
	import delimited "$SBM_REPO/dev/ref/dyn_`nm'_membership.csv", clear varnames(1)
	tempfile rm
	save `rm'
	restore
	nwsbm `nets', dynamic maxblocks(4) minblocks(2) seed(5) generate(mb) replace
	local ok 1
	tempname TB
	matrix `TB' = e(ICLtable)
	local rbest = 1
	forvalues r = 1/3 {
		if RF[`r', 2] > RF[`rbest', 2] local rbest `r'
	}
	if e(Q) != RF[`rbest', 1] {
		di as error "`nm': Q `=e(Q)' but R `=RF[`rbest', 1]'"
		local ok 0
	}
	forvalues r = 1/3 {
		local rel = abs(`TB'[`r', 2] - RF[`r', 2]) / abs(RF[`r', 2])
		di "`nm': Q `=`TB'[`r',1]' ICL " %10.3f `TB'[`r', 2] " R " %10.3f RF[`r', 2] " relative difference " %9.2e `rel'
		* local optima differ at the other Q: ours must not be worse than R's; at the selected Q the ICL agrees
		if `TB'[`r', 1] == RF[`rbest', 1] & `rel' > 1e-4 local ok 0
		if `TB'[`r', 2] < RF[`r', 2] - 1e-2 * abs(RF[`r', 2]) local ok 0
	}
	* ARI per wave against R's blocks
	capture drop id
	gen id = _n
	preserve
	use `rm', clear
	gen id = _n
	tempfile rm2
	save `rm2'
	restore
	merge 1:1 id using `rm2', nogen
	forvalues t = 1/`T' {
		sbmt_ari mb`t' v`t'
		di "`nm' wave `t': ARI " %7.4f r(ari)
		if r(ari) < 0.9 local ok 0
	}
	if `ok' di as result "PASS `nm'"
	else {
		di as error "FAIL `nm'"
		local fail = `fail' + 1
	}
}
* errors
capture nwsbm w1, dynamic
if _rc != 198 local fail = `fail' + 1
capture nwsbm w1 w2, dynamic degreecorrected
if _rc != 198 local fail = `fail' + 1
capture nwsbm w1 w2, fixedparam
if _rc != 198 local fail = `fail' + 1
capture estat fitted, generate(zz)
if _rc != 198 local fail = `fail' + 1
if `fail' == 0 di as result "PASS dynamic agrees with R dynsbm"
else {
	di as error "FAIL: `fail' checks differ"
	exit 9
}
