* model(zigaussian), two-mode model(zipoisson) and two-mode degreecorrected covariates (no counterpart in R; references of dev/ref_zi2.R, independent closed forms, optim, glm):
* one block equals the independent ML fit; planted blocks are recovered with block parameters within sampling error; for a tiny network the variational bound J does not exceed the exact
* maximum marginal likelihood over all 2^8 partitions and is within 6 of it (the Gaussian bound is looser than the Poisson one on 28 dyads).
do cscripts/nwsbm_testlib.do
local fail 0
* ---------- zero-inflated Gaussian, one-mode
foreach spec in "zig_u 90 0 3" "zig_d 70 1 2" {
	tokenize `spec'
	local nm `1'
	local n `2'
	local dir `3'
	local rq `4'
	clear
	sbmt_mknetv g, ref(`nm') n(`n') dir(`dir')
	preserve
	import delimited "$SBM_REPO/dev/ref/`nm'_oneblock.csv", clear varnames(1)
	local rz0 = z0[1]
	local rmu = mu[1]
	local rs2 = s2[1]
	local rll = ll[1]
	restore
	quietly nwsbm g, blocks(1) model(zigaussian) seed(3)
	local d1 = abs(e(zeroprob)[1, 1] - `rz0') + abs(e(pi)[1, 1] - `rmu') + abs(e(sigma2) - `rs2')
	local d2 = abs(e(PL) - `rll') / abs(`rll')
	di "`nm' one block: parameter difference " %9.2e `d1' ", PL relative difference " %9.2e `d2'
	if `d1' > 1e-6 | `d2' > 1e-7 local fail = `fail' + 1
	nwsbm g, maxblocks(5) model(zigaussian) seed(3) generate(mb) replace
	local ok = (e(Q) == `rq')
	preserve
	import delimited "$SBM_REPO/dev/ref/`nm'_truth.csv", clear varnames(1)
	rename block tb
	gen id = _n
	tempfile tr
	save `tr'
	import delimited "$SBM_REPO/dev/ref/`nm'_pairml.csv", clear varnames(1)
	tempfile pm
	save `pm'
	restore
	capture drop id
	gen id = _n
	merge 1:1 id using `tr', nogen
	sbmt_ari mb tb
	local ari = r(ari)
	di "`nm': Q " e(Q) " (planted `rq'), ARI " %6.4f `ari'
	if !`ok' | `ari' < 0.95 local fail = `fail' + 1
	if `ok' {
		forvalues k = 1/`rq' {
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
				quietly summarize mu if q == `a' & l == `b'
				local rm = r(mean)
				if abs(e(zeroprob)[`k', `l'] - `rz') > 0.05 | abs(e(pi)[`k', `l'] - `rm') > 0.1 local worst = `worst' + 1
			}
		}
		restore
		di "`nm': block pairs outside the tolerance: `worst'"
		if `worst' > 0 local fail = `fail' + 1
	}
}
clear
sbmt_mknetv t, ref(zig_tiny) n(8) dir(0)
preserve
import delimited "$SBM_REPO/dev/ref/zig_tiny_exact.csv", clear varnames(1)
local ex = ll[1]
restore
quietly nwsbm t, blocks(2) model(zigaussian) seed(3) restarts(30)
di "zig tiny: J " %9.4f e(J) ", exact maximum " %9.4f `ex' ", gap " %7.4f (`ex' - e(J))
if e(J) > `ex' + 1e-6 | `ex' - e(J) > 6 local fail = `fail' + 1
* ---------- two-mode zero-inflated Poisson
clear
sbmt_mknet2 b, ref(zipb) n1(40) n2(50) valued
preserve
import delimited "$SBM_REPO/dev/ref/zipb_oneblock.csv", clear varnames(1)
local rll = ll[1]
local rz0 = z0[1]
local rlam = lam[1]
import delimited "$SBM_REPO/dev/ref/zipb_pairml.csv", clear varnames(1)
mkmat z0 lam, matrix(PM)
restore
quietly nwsbm b, blocks(1 1) model(zipoisson) seed(3)
di "zipb one block: PL relative difference " %9.2e abs(e(PL) - `rll') / abs(`rll') ", |dz0| + |dlam| " %9.2e abs(e(zeroprob)[1, 1] - `rz0') + abs(e(pi)[1, 1] - `rlam')
if abs(e(PL) - `rll') / abs(`rll') > 1e-7 | abs(e(zeroprob)[1, 1] - `rz0') + abs(e(pi)[1, 1] - `rlam') > 2e-3 local fail = `fail' + 1
nwsbm b, maxblocks(3 3) model(zipoisson) seed(3)
di "zipb: blocks " e(Q1) " x " e(Q2)
if e(Q1) != 2 | e(Q2) != 2 local fail = `fail' + 1
else {
	tempname R Z
	matrix `R' = e(pi)
	matrix `Z' = e(zeroprob)
	* planted pairs (row block q, column block l): PM rows 1 = (1,1), 2 = (1,2), 3 = (2,1), 4 = (2,2); fitted matrix may have rows and columns in any order and be transposed
	mata: st_numscalar("__dev", sbmt_zi2dev(st_matrix("`R'"), st_matrix("`Z'"), st_matrix("PM")))
	di "zipb: smallest deviation over block orders " %7.4f scalar(__dev)
	if scalar(__dev) > 0.25 local fail = `fail' + 1
}
* ---------- two-mode degree-corrected Poisson with a covariate
clear
sbmt_mknet2 d, ref(dccb) n1(40) n2(50) valued
sbmt_mkcov x1, file("$SBM_REPO/dev/ref/dccb_cov1.csv") dir(2)
preserve
import delimited "$SBM_REPO/dev/ref/dccb_glm.csv", clear varnames(1)
local rb = beta[1]
local rll = ll[1]
restore
quietly nwsbm d, blocks(1 1) model(poisson) degreecorrected covariates(x1) seed(3)
di "dccb one block: |beta - glm| " %9.2e abs(e(beta)[1, 1] - `rb') ", PL relative difference " %9.2e abs(e(PL) - `rll') / abs(`rll')
if abs(e(beta)[1, 1] - `rb') > 1e-4 | abs(e(PL) - `rll') / abs(`rll') > 1e-6 local fail = `fail' + 1
nwsbm d, maxblocks(3 3) model(poisson) degreecorrected covariates(x1) seed(3)
di "dccb: blocks " e(Q1) " x " e(Q2) ", beta " %7.4f e(beta)[1, 1] " (glm " %7.4f `rb' ")"
if e(Q1) != 2 | e(Q2) != 2 | abs(e(beta)[1, 1] - `rb') > 0.1 local fail = `fail' + 1
if `fail' == 0 di as result "PASS zero-inflated Gaussian, two-mode zero-inflated Poisson, two-mode degree-corrected covariates"
else {
	di as error "FAIL: `fail' checks"
	exit 9
}
