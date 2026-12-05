* icl(exact) for the Gaussian model with covariates: equals an independent computation (dev/ref_exact_gcov.R: multivariate normal marginal for the block means and
* coefficients, numerical integration over the variance) at the partition of R sbm; selection of the number of blocks by it; errors for the unsupported cases.
do cscripts/nwsbm_testlib.do
local fail 0
clear
sbmt_mknetv g, ref(cg_u_n80_Q2) n(80) dir(0)
sbmt_mkcov x1, file("$SBM_REPO/dev/ref/cg_u_n80_Q2_cov1.csv") dir(0)
preserve
import delimited "$SBM_REPO/dev/ref/exact_gcov_ref.csv", clear varnames(1)
local ref = icl[1]
restore
nwsbm g, blocks(2) model(gaussian) covariates(x1) icl(exact) seed(5) generate(mb) replace
preserve
import delimited "$SBM_REPO/dev/ref/cg_u_n80_Q2_membership.csv", clear varnames(1)
rename block rb
tempfile rm
save `rm'
restore
capture drop id
gen id = _n
merge 1:1 id using `rm', nogen
sbmt_ari mb rb
local ari = r(ari)
local rel = abs(e(ICL) - `ref') / abs(`ref')
di "exact ICL nwsbm " %12.5f e(ICL) " R " %12.5f `ref' " relative difference " %9.2e `rel' "; ARI " %6.4f `ari'
if `ari' < 0.99 | `rel' > 1e-6 local fail = `fail' + 1
* selection by the exact ICL
nwsbm g, maxblocks(4) model(gaussian) covariates(x1) icl(exact) seed(5)
di "selected Q = " e(Q)
if e(Q) != 2 local fail = `fail' + 1
* unsupported cases
capture nwsbm g, blocks(2) model(poisson) covariates(x1) icl(exact)
if _rc != 198 local fail = `fail' + 1
capture nwsbm g, blocks(2) model(gaussian) covariates(x1) blockvar icl(exact)
if _rc != 198 local fail = `fail' + 1
if `fail' == 0 di as result "PASS exact ICL with covariates"
else {
	di as error "FAIL: `fail' checks"
	exit 9
}
