* Identity regression: fixed-seed fits of the existing models, ICL table written at full precision to $IDOUT.
* Run from the root of a repository with: NWSBM_TAG=x NWSBM_IDOUT=<file> StataBE -e do dev/identity_run.do (the same file runs in the old and in the new tree).
do cscripts/nwsbm_testlib.do
local outf : env NWSBM_IDOUT
tempname fh
file open `fh' using "`outf'", write replace text
capture program drop idrec
program idrec
	args fh tag
	matrix T = e(ICLtable)
	forvalues r = 1/`=rowsof(T)' {
		file write `fh' "`tag',`r'"
		forvalues c = 1/`=colsof(T)' {
			file write `fh' "," %21.15e (T[`r', `c'])
		}
		file write `fh' _n
	}
end
local fix "pp_u_n60_Q2 60 0 pp_u_n150_Q3 150 0 pp_d_n100_Q3 100 1 miss_u_n80_Q3 80 0 miss_d_n80_Q2 80 1"
forvalues f = 1(3)15 {
	local nm : word `f' of `fix'
	local n : word `=`f'+1' of `fix'
	local dir : word `=`f'+2' of `fix'
	sbmt_mknet g, ref(`nm') n(`n') dir(`dir')
	quietly nwsbm g, maxblocks(5) seed(7) nodisplay
	idrec `fh' `nm'
}
local fix "po_u_n100_Q3 100 0 poisson po_d_n100_Q2 100 1 poisson po_miss_u_n80_Q2 80 0 poisson ga_u_n100_Q3 100 0 gaussian ga_d_n100_Q2 100 1 gaussian ga_miss_u_n80_Q2 80 0 gaussian"
forvalues f = 1(4)24 {
	local nm : word `f' of `fix'
	local n : word `=`f'+1' of `fix'
	local dir : word `=`f'+2' of `fix'
	local mod : word `=`f'+3' of `fix'
	sbmt_mknetv g, ref(`nm') n(`n') dir(`dir')
	quietly nwsbm g, maxblocks(4) model(`mod') seed(7) nodisplay
	idrec `fh' `nm'
	if "`mod'" == "gaussian" {
		quietly nwsbm g, maxblocks(3) model(gaussian) blockvar seed(7) nodisplay
		idrec `fh' `nm'_bv
	}
}
local fix "lbm_ber_40x60 40 60 bernoulli lbm_po_40x60 40 60 poisson lbm_ga_40x60 40 60 gaussian lbm_ber_miss_50x50 50 50 bernoulli"
forvalues f = 1(4)16 {
	local nm : word `f' of `fix'
	local n1 : word `=`f'+1' of `fix'
	local n2 : word `=`f'+2' of `fix'
	local mod : word `=`f'+3' of `fix'
	sbmt_mknet2 g, ref(`nm') n1(`n1') n2(`n2') valued
	quietly nwsbm g, model(`mod') maxblocks(3 3) seed(7) nodisplay
	idrec `fh' `nm'
}
local fix "cb_u_n100_Q3 100 0 bernoulli 1 cp_u_n80_Q3 80 0 poisson 1 cg_d_n70_Q3 70 1 gaussian 1"
forvalues f = 1(5)15 {
	local nm : word `f' of `fix'
	local n : word `=`f'+1' of `fix'
	local dir : word `=`f'+2' of `fix'
	local mod : word `=`f'+3' of `fix'
	local np : word `=`f'+4' of `fix'
	sbmt_mknetv g, ref(`nm') n(`n') dir(`dir')
	local covs
	forvalues k = 1/`np' {
		sbmt_mkcov x`k', file("$SBM_REPO/dev/ref/`nm'_cov`k'.csv") dir(`dir')
		local covs `covs' x`k'
	}
	quietly nwsbm g, maxblocks(3) model(`mod') covariates(`covs') seed(7) nodisplay
	idrec `fh' `nm'
}
local fix "bb_u 90 0 2 bernoulli bernoulli bbp_u 90 0 3 bernoulli bernoulli poisson bp_d 100 1 2 bernoulli poisson"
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
	quietly nwsbm `nets', model(`models') maxblocks(4) seed(7) selfloops nodisplay
	idrec `fh' mx_`nm'
	quietly nwsbm `nets', model(`models') maxblocks(3) seed(3) nodisplay
	idrec `fh' mx2_`nm'
}
file close `fh'
di as result "PASS identity run written"
