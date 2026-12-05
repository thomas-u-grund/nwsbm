* estat fitted / simulate / gof / bootstrap after fits with degree correction, covariates (also with degree correction), zero inflation, and fitted / simulate / gof after multiplex and
* dynamic fits (no counterpart in R except sbm predict() for the plain model, tested in test_nwsbm_post). Checks by brute force: the fitted mean tie of a simulated sample matches
* the fitted expectation (Monte Carlo, many draws), identities for the degree-corrected model, bootstrap SEs finite and of the right order, errors.
do cscripts/nwsbm_testlib.do
local fail 0
* helper: compare the mean of nsim simulated networks with the fitted values (mean over ties); relative difference below tol
capture program drop chk_mc
program chk_mc, rclass
	syntax name(name=stub), TOL(real) [NSIM(integer 150)]
	quietly estat fitted, generate(`stub'_f) replace
	local fm = r(mean)
	quietly estat simulate, generate(`stub'_s) nsim(`nsim') seed(5) replace
	local acc 0
	forvalues s = 1/`nsim' {
		nwtomata `stub'_s_`s', mat(SM)
		mata: st_numscalar("__d", sum(SM) / (rows(SM) * (rows(SM) - 1)))
		local acc = `acc' + scalar(__d)
	}
	local sm = `acc' / `nsim'
	return scalar rel = abs(`sm' - `fm') / abs(`fm')
	return scalar fitted = `fm'
	return scalar simulated = `sm'
end

* mean tie value of a network
capture program drop chk_dens
program chk_dens, rclass
	args net
	nwtomata `net', mat(DM)
	mata: st_numscalar("__d", sum(DM) / (rows(DM) * (rows(DM) - 1)))
	return scalar d = scalar(__d)
end
foreach spec in "dcu 0 poisson dc_u_n150_Q3 150 3 dc" "dcd 1 poisson dc_d_n120_Q2 120 2 dc" "zipu 0 zipoisson zip_u 90 3 zi" "zigu 0 zigaussian zig_u 90 3 zi" "cbu 0 bernoulli cb_u_n100_Q3 100 3 cov" "dccu 0 poisson dcc_u_n90_Q2 90 2 dccov" {
	{
		tokenize `spec'
		local tag `1'
		local dir `2'
		local mod `3'
		local fx `4'
		local n `5'
		local q `6'
		local kind `7'
		clear
		sbmt_mknetv g, ref(`fx') n(`n') dir(`dir')
		local opts ""
		if "`kind'" == "dc" local opts "degreecorrected"
		if "`kind'" == "cov" | "`kind'" == "dccov" {
			sbmt_mkcov x1, file("$SBM_REPO/dev/ref/`fx'_cov1.csv") dir(`dir')
			local opts "`opts' covariates(x1)"
			if "`kind'" == "dccov" local opts "`opts' degreecorrected"
		}
		quietly nwsbm g, blocks(`q') model(`mod') `opts' seed(3)
		chk_mc `tag', tol(0.05) nsim(150)
		local rel = r(rel)
		di "`tag': fitted mean tie value " %9.5f r(fitted) ", mean of 150 simulated networks " %9.5f r(simulated) ", relative difference " %8.4f `rel'
		if `rel' > 0.05 local fail = `fail' + 1
		quietly estat gof, nsim(60) seed(2)
		matrix G = r(gof)
		di "`tag': estat gof, observed mean tie " %9.5f G[1, 1] ", simulated " %9.5f G[1, 2] " (SD " %8.5f G[1, 3] ")"
		if abs(G[1, 1] - G[1, 2]) > 4 * G[1, 3] local fail = `fail' + 1
		quietly estat bootstrap, reps(20) seed(4) restarts(1)
		matrix S = r(se_pi)
		mata: st_numscalar("__ok", all(st_matrix("S") :< .) & all(st_matrix("S") :>= 0))
		di "`tag': bootstrap SE of pi finite: " scalar(__ok)
		if scalar(__ok) == 0 local fail = `fail' + 1
		if "`kind'" == "cov" | "`kind'" == "dccov" {
			matrix SB = r(se_beta)
			di "`tag': beta " %8.4f e(beta)[1, 1] " bootstrap SE " %8.4f SB[1, 1] " conditional SE " %8.4f e(se_beta)[1, 1]
			if SB[1, 1] >= . | SB[1, 1] <= 0 | SB[1, 1] > 5 * e(se_beta)[1, 1] local fail = `fail' + 1
		}
		if "`kind'" == "zi" {
			matrix SZ = r(se_zeroprob)
			mata: st_numscalar("__ok", all(st_matrix("SZ") :< .))
			if scalar(__ok) == 0 local fail = `fail' + 1
		}
		quietly estat gof, ppc nsim(20) seed(1)
		if r(nsim) != 20 local fail = `fail' + 1
	}
}
* ---- multiplex
clear
sbmt_mknetv m1, ref(mx_bb_u_L1) n(90) dir(0)
sbmt_mknetv m2, ref(mx_bb_u_L2) n(90) dir(0)
quietly nwsbm m1 m2, blocks(3) selfloops seed(3)
quietly estat fitted, generate(mf) replace
foreach l in 1 2 {
	chk_dens mf`l'
	local fd`l' = r(d)
}
quietly estat simulate, generate(ms) nsim(120) seed(6) replace
foreach l in 1 2 {
	local acc 0
	forvalues s = 1/120 {
		chk_dens ms_`s'_`l'
		local acc = `acc' + r(d)
	}
	local sd`l' = `acc' / 120
	di "multiplex layer `l': fitted density " %8.5f `fd`l'' ", simulated " %8.5f `sd`l''
	if abs(`sd`l'' - `fd`l'') / `fd`l'' > 0.05 local fail = `fail' + 1
}
quietly estat gof, nsim(40) seed(1)
matrix G1 = r(gof1)
matrix G2 = r(gof2)
di "multiplex gof, layer 1 observed mean tie " %8.5f G1[1, 1] ", simulated " %8.5f G1[1, 2] " (SD " %8.5f G1[1, 3] ")"
if abs(G1[1, 1] - G1[1, 2]) > 4 * G1[1, 3] | abs(G2[1, 1] - G2[1, 2]) > 4 * G2[1, 3] local fail = `fail' + 1
capture estat bootstrap
if _rc != 198 local fail = `fail' + 1
* ---- dynamic
clear
forvalues t = 1/4 {
	sbmt_mknetv w`t', ref(dyn_u_T`t') n(60) dir(0)
}
quietly nwsbm w1 w2 w3 w4, dynamic blocks(3) seed(5)
quietly estat fitted, generate(df) replace
quietly estat simulate, generate(ds) nsim(120) seed(6) replace
forvalues t = 1/4 {
	chk_dens df`t'
	local fd = r(d)
	local acc 0
	forvalues s = 1/120 {
		chk_dens ds_`s'_`t'
		local acc = `acc' + r(d)
	}
	di "dynamic wave `t': fitted density (blocks fixed at the most probable ones) " %8.5f `fd' ", simulated from the Markov chain " %8.5f `acc' / 120
	if abs(`acc' / 120 - `fd') / `fd' > 0.15 local fail = `fail' + 1
}
quietly estat gof, nsim(40) seed(1)
matrix G = r(gof1)
if abs(G[1, 1] - G[1, 2]) > 5 * G[1, 3] local fail = `fail' + 1
if `fail' == 0 di as result "PASS estat after degree-corrected, covariate, zero-inflated, multiplex and dynamic fits"
else {
	di as error "FAIL: `fail' checks"
	exit 9
}
