* estat bootstrap: parametric bootstrap of pi and alpha. Checks: the fit and its memberships are unchanged afterwards; the standard errors of
* the block parameters are close to the binomial standard errors sqrt(p (1-p) / N_ql) of the known partition (the memberships are well determined in
* this network, so the two should agree within 35 percent); the standard errors grow when the network gets smaller; errors.
do cscripts/nwsbm_testlib.do
local fail 0
sbmt_mknet g, ref(pp_u_n150_Q3) n(150) dir(0)
quietly nwsbm g, blocks(3) seed(7)
matrix PI0 = e(pi)
matrix BS0 = e(blocksize)
estat bootstrap, reps(60) seed(5)
matrix SE = r(se_pi)
forvalues a = 1/3 {
	forvalues c = `a'/3 {
		local N = cond(`a' == `c', BS0[1, `a'] * (BS0[1, `a'] - 1) / 2, BS0[1, `a'] * BS0[1, `c'])
		local p = PI0[`a', `c']
		local th = sqrt(`p' * (1 - `p') / `N')
		local r = SE[`a', `c'] / `th'
		di "pi[`a',`c'] bootstrap SE " %8.5f SE[`a', `c'] " binomial SE " %8.5f `th' " ratio " %6.3f `r'
		if `r' < 0.65 | `r' > 1.35 local fail = `fail' + 1
	}
}
matrix PI1 = e(pi)
mata: st_numscalar("__d", max(abs(st_matrix("PI0") - st_matrix("PI1"))))
if scalar(__d) != 0 local fail = `fail' + 1
estat fitted, generate(fp) replace
estat gof, nsim(20) seed(1)
* a smaller network has larger standard errors
sbmt_mknet g2, ref(pp_u_n60_Q2) n(60) dir(0)
quietly nwsbm g2, blocks(2) seed(7)
estat bootstrap, reps(40) seed(5)
matrix SE2 = r(se_pi)
quietly nwsbm g, blocks(2) seed(7)
estat bootstrap, reps(40) seed(5)
matrix SE1 = r(se_pi)
if SE2[1, 1] < SE1[1, 1] local fail = `fail' + 1
capture estat bootstrap, reps(5)
if _rc != 198 local fail = `fail' + 1
if `fail' == 0 di as result "PASS bootstrap"
else {
	di as error "FAIL: `fail' checks failed"
	exit 9
}
