* model(zipoisson): zero-inflated Poisson block model (no counterpart in R sbm; checked against independent computations of dev/ref_zip.R):
* (1) one block: the plugin's estimates equal (within 2e-3, the precision of optim) the ML estimates of an independent optim() fit and PL equals the maximal log likelihood; (2) planted partitions of an undirected and a
* directed network: Q recovered by the ICL, ARI >= 0.95, block parameters within sampling error of the block-pair ML estimates at the planted partition; (3) tiny network (8 actors):
* the variational lower bound J does not exceed the exact maximum of the marginal likelihood over all 2^8 partitions and is within 2 of it.
do cscripts/nwsbm_testlib.do
local fail 0
foreach spec in "zip_u 90 0 3" "zip_d 70 1 2" {
	tokenize `spec'
	local nm `1'
	local n `2'
	local dir `3'
	local rq `4'
	clear
	sbmt_mknetv g, ref(`nm') n(`n') dir(`dir')
	* one block
	quietly nwsbm g, blocks(1) model(zipoisson) seed(3)
	preserve
	import delimited "$SBM_REPO/dev/ref/`nm'_oneblock.csv", clear varnames(1)
	local rz0 = z0[1]
	local rlam = lam[1]
	local rll = ll[1]
	restore
	local d1 = abs(e(zeroprob)[1, 1] - `rz0') + abs(e(pi)[1, 1] - `rlam')
	local d2 = abs(e(PL) - `rll') / abs(`rll')
	di "`nm' one block: |dz0| + |dlambda| = " %9.2e `d1' ", PL relative difference " %9.2e `d2'
	if `d1' > 2e-3 | `d2' > 1e-7 local fail = `fail' + 1
	* planted structure
	nwsbm g, maxblocks(5) model(zipoisson) seed(3) generate(mb) replace
	local ok = (e(Q) == `rq')
	preserve
	import delimited "$SBM_REPO/dev/ref/`nm'_truth.csv", clear varnames(1)
	rename block tb
	tempfile tr
	save `tr'
	import delimited "$SBM_REPO/dev/ref/`nm'_pairml.csv", clear varnames(1)
	tempfile pm
	save `pm'
	restore
	capture drop id
	gen id = _n
	preserve
	use `tr', clear
	gen id = _n
	tempfile tr2
	save `tr2'
	restore
	merge 1:1 id using `tr2', nogen
	sbmt_ari mb tb
	local ari = r(ari)
	di "`nm': Q " e(Q) " (planted `rq'), ARI " %6.4f `ari'
	if !`ok' | `ari' < 0.95 local fail = `fail' + 1
	if `ok' {
		* block parameters at the planted partition (blocks matched by the modal planted block)
		forvalues k = 1/`rq' {
			quietly summarize tb if mb == `k'
			local tm`k' = round(r(mean))
			quietly tabulate tb if mb == `k', matrow(MR)
			quietly tabulate tb if mb == `k', matcell(MC)
			mata: st_local("tm`k'", strofreal(st_matrix("MR")[(select(1::rows(st_matrix("MC")), st_matrix("MC") :== max(st_matrix("MC"))))[1]]))
		}
		preserve
		use `pm', clear
		local worst 0
		forvalues k = 1/`rq' {
			forvalues l = 1/`rq' {
				local a = min(`tm`k'', `tm`l'')
				local b = max(`tm`k'', `tm`l'')
				if `dir' {
					local a = `tm`k''
					local b = `tm`l''
				}
				quietly summarize z0 if q == `a' & l == `b'
				local rz = r(mean)
				quietly summarize lam if q == `a' & l == `b'
				local rl = r(mean)
				local dz = abs(e(zeroprob)[`k', `l'] - `rz')
				local dl = abs(e(pi)[`k', `l'] - `rl') / `rl'
				if `dz' > 0.08 | `dl' > 0.15 local worst = `worst' + 1
			}
		}
		restore
		di "`nm': block pairs outside the tolerance (0.08 in the zero probability, 15% in the rate): `worst'"
		if `worst' > 0 local fail = `fail' + 1
	}
}
* tiny network
clear
sbmt_mknetv t, ref(zip_tiny) n(8) dir(0)
preserve
import delimited "$SBM_REPO/dev/ref/zip_tiny_exact.csv", clear varnames(1)
local ex = ll[1]
restore
quietly nwsbm t, blocks(2) model(zipoisson) seed(3) restarts(30)
di "tiny: J " %9.4f e(J) ", exact maximum marginal log likelihood " %9.4f `ex' ", gap " %7.4f (`ex' - e(J))
if e(J) > `ex' + 1e-6 | `ex' - e(J) > 2 local fail = `fail' + 1
* post-estimation works after a zero-inflated fit
quietly estat bootstrap, reps(10) restarts(1)
estat fitted, generate(zzf) replace
* errors
capture nwsbm g, model(zipoisson) degreecorrected
if _rc != 198 local fail = `fail' + 1
capture nwsbm g, model(zipoisson) icl(exact)
if _rc != 198 local fail = `fail' + 1
sbmt_mknetv gm, ref(ex_ga_u) n(100) dir(0)
capture nwsbm gm, model(zipoisson) blocks(2)
if _rc != 198 local fail = `fail' + 1
if `fail' == 0 di as result "PASS zero-inflated Poisson block model"
else {
	di as error "FAIL: `fail' checks"
	exit 9
}
