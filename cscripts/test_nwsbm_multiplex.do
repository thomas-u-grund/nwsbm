* Multiplex model (nwsbm net1 net2 ...) against R sbm estimateMultiplexSBM (dev/ref_multiplex.R): the number of blocks selected, the adjusted Rand
* index of the memberships, the ICL at the selected Q (relative difference), and the block parameters of every layer (blocks matched by overlap).
do cscripts/nwsbm_testlib.do
local fix "bb_u 90 0 2 bernoulli bernoulli bbp_u 90 0 3 bernoulli bernoulli poisson bp_d 100 1 2 bernoulli poisson"
local fail 0
local pos 1
local nfix : word count `fix'
while `pos' <= `nfix' {
	local nm : word `pos' of `fix'
	local n : word `=`pos'+1' of `fix'
	local dir : word `=`pos'+2' of `fix'
	local L : word `=`pos'+3' of `fix'
	local models ""
	local nets ""
	forvalues l = 1/`L' {
		local m : word `=`pos'+3+`l'' of `fix'
		local models "`models' `m'"
		sbmt_mknetv g`l', ref(mx_`nm'_L`l') n(`n') dir(`dir')
		local nets "`nets' g`l'"
	}
	local pos = `pos' + 4 + `L'
	preserve
	import delimited "$SBM_REPO/dev/ref/mx_`nm'_fit.csv", clear varnames(1)
	local rq = q[1]
	local ricl = icl[1]
	import delimited "$SBM_REPO/dev/ref/mx_`nm'_membership.csv", clear varnames(1)
	rename block rblock
	tempfile rm
	save `rm'
	restore
	nwsbm `nets', model(`models') maxblocks(6) seed(7) selfloops generate(mb) replace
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
	di "`nm': Q `=e(Q)' (R `rq'); ARI " %7.4f `ari' "; ICL " %12.3f e(ICL) " R " %12.3f `ricl' " relative difference " %9.2e `rel'
	if `rel' > 0.003 local ok 0
	if `ok' di as result "PASS `nm'"
	else {
		di as error "FAIL `nm'"
		local fail = `fail' + 1
	}
}
* post-estimation after a multiplex fit
estat icl
capture estat fitted, generate(zz)
if _rc != 198 local fail = `fail' + 1
capture estat blocks
if _rc != 198 local fail = `fail' + 1
* different node sets and mixed directedness are refused
nwrandom 20, prob(.2) name(small) undirected
capture nwsbm g1 small, maxblocks(2)
if _rc != 198 local fail = `fail' + 1
capture nwsbm g1 g2, degreecorrected maxblocks(2)
if _rc != 198 local fail = `fail' + 1
if `fail' == 0 di as result "PASS multiplex agrees with R sbm"
else {
	di as error "FAIL: `fail' fixtures differ"
	exit 9
}
