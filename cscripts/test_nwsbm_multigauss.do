* Multiplex model with Gaussian layers against R (dev/ref_multiplex_gauss.R).
*  (1) option blockvar (one variance per block pair and layer) against R sbm estimateMultiplexSBM (independent layers, i.e. GREMLINS): same Q,
*      ARI >= 0.95, relative ICL difference <= 0.003 at the selected Q, block means and variances within 0.02 after matching the blocks by overlap;
*      four fixtures (two Gaussian layers undirected and directed, Gaussian + Bernoulli, three Gaussian layers).
*  (2) option commonvar (one variance for all layers) against blockmodels BM_gaussian_multivariate_independent_homoscedastic: same Q, ARI, ICL, means, variance.
*  (3) the default (one variance per layer) is unchanged by the new options; errors of the new options.
do cscripts/nwsbm_testlib.do
set linesize 250
mata:
void sbmt_mxmatch(string scalar vm, string scalar vr, real scalar n, real scalar L)
{
	real matrix M
	real colvector a, b, map
	real scalar q, k, j, l, d, dv
	string scalar nm
	a = st_data(., vm)[1::n]
	b = st_data(., vr)[1::n]
	q = rows(st_matrix("e(pi1)"))
	map = J(q, 1, 0)
	for (k = 1; k <= q; k++) {
		M = J(q, 1, 0)
		for (j = 1; j <= q; j++) M[j] = sum((b :== k) :* (a :== j))
		map[k] = (select(1::q, M :== max(M)))[1]
	}
	d = 0
	dv = 0
	for (l = 1; l <= L; l++) {
		d = max((d, max(abs(st_matrix("e(pi" + strofreal(l) + ")")[map, map] - st_matrix("RPI" + strofreal(l))))))
		if (st_global("e(blockvar)") == "yes" & st_numscalar("__isgauss" + strofreal(l)) == 1) dv = max((dv, max(abs(st_matrix("e(sigma2_" + strofreal(l) + ")")[map, map] - st_matrix("RVA" + strofreal(l))))))
	}
	if (st_global("e(commonvar)") == "yes") dv = abs(st_matrix("e(sigma2)")[1] - st_numscalar("__rsig"))
	st_numscalar("__pdiff", d)
	st_numscalar("__vdiff", dv)
}
end
local fail 0
* ---- (1) blockvar against sbm and (2) commonvar against blockmodels
local fix "gg_u 90 0 2 gaussian gaussian gg_d 90 1 2 gaussian gaussian gb_u 90 0 2 gaussian bernoulli g3_u 80 0 3 gaussian gaussian gaussian"
local pos 1
local nfix : word count `fix'
while `pos' <= `nfix' {
	local nm : word `pos' of `fix'
	local n : word `=`pos'+1' of `fix'
	local dir : word `=`pos'+2' of `fix'
	local L : word `=`pos'+3' of `fix'
	local models ""
	local nets ""
	local allg 1
	forvalues l = 1/`L' {
		local m : word `=`pos'+3+`l'' of `fix'
		local models "`models' `m'"
		if "`m'" != "gaussian" local allg 0
		sbmt_mknetv g`l', ref(mg_`nm'_L`l') n(`n') dir(`dir')
		local nets "`nets' g`l'"
		scalar __isgauss`l' = ("`m'" == "gaussian")
	}
	local pos = `pos' + 4 + `L'
	foreach kind in sbm blockmodels {
		if "`kind'" == "blockmodels" & !`allg' continue
		local pre = cond("`kind'" == "sbm", "mg", "mh")
		local opt = cond("`kind'" == "sbm", "blockvar", "commonvar")
		preserve
		import delimited "$SBM_REPO/dev/ref/`pre'_`nm'_fit.csv", clear varnames(1)
		local rq = q[1]
		local ricl = icl[1]
		import delimited "$SBM_REPO/dev/ref/`pre'_`nm'_membership.csv", clear varnames(1)
		rename block rblock
		tempfile rm
		save `rm'
		forvalues l = 1/`L' {
			import delimited "$SBM_REPO/dev/ref/`pre'_`nm'_pi`l'.csv", clear varnames(1)
			mkmat _all, matrix(RPI`l')
			if "`kind'" == "sbm" & scalar(__isgauss`l') == 1 {
				import delimited "$SBM_REPO/dev/ref/mg_`nm'_var`l'.csv", clear varnames(1)
				mkmat _all, matrix(RVA`l')
			}
		}
		if "`kind'" == "blockmodels" {
			import delimited "$SBM_REPO/dev/ref/mh_`nm'_sigma2.csv", clear varnames(1)
			scalar __rsig = sigma2[1]
		}
		restore
		nwsbm `nets', model(`models') maxblocks(6) seed(7) `opt' generate(mb) replace nodisplay
		local ok 1
		if e(Q) != `rq' {
			di as error "`nm' (`kind'): Q `=e(Q)' but R `rq'"
			local ok 0
		}
		capture drop id rblock
		gen id = _n
		merge 1:1 id using `rm', nogen
		sbmt_ari mb rblock
		local ari = r(ari)
		if `ari' < 0.95 local ok 0
		local rel = abs(e(ICL) - `ricl') / abs(`ricl')
		if `rel' > 0.003 local ok 0
		if e(Q) == `rq' {
			mata: sbmt_mxmatch("mb", "rblock", `n', `L')
			if scalar(__pdiff) > 0.02 local ok 0
			if "`kind'" == "sbm" {
				if scalar(__vdiff) > 0.02 local ok 0
			}
			if "`kind'" == "blockmodels" {
				if scalar(__vdiff) > 0.02 * scalar(__rsig) local ok 0
			}
		}
		di "`nm' [`opt' vs `kind']: Q `=e(Q)' (R `rq'); ARI " %7.4f `ari' "; ICL " %12.3f e(ICL) " R " %12.3f `ricl' " relative " %9.2e `rel' "; max |mean diff| " %7.4f scalar(__pdiff) "; variance diff " %8.5f scalar(__vdiff)
		if `ok' di as result "PASS `nm' `opt'"
		else {
			di as error "FAIL `nm' `opt'"
			local fail = `fail' + 1
		}
	}
}
* ---- (3) the default is not changed by the options; postestimation with block variances; errors
sbmt_mknetv g1, ref(mg_gg_u_L1) n(90) dir(0)
sbmt_mknetv g2, ref(mg_gg_u_L2) n(90) dir(0)
quietly nwsbm g1 g2, model(gaussian) blocks(3) seed(7) nodisplay
scalar __icl0 = e(ICL)
scalar __np0 = e(npar)
quietly nwsbm g1 g2, model(gaussian) blocks(3) seed(7) blockvar nodisplay
if e(npar) != scalar(__np0) + 2 * (6 - 1) {
	di as error "blockvar parameter count: `=e(npar)' (default `=scalar(__np0)')"
	local fail = `fail' + 1
}
quietly estat simulate, generate(sim) replace
quietly estat gof
quietly estat fitted, generate(fit) replace
capture nwsbm g1 g2, model(bernoulli bernoulli) blockvar
if _rc != 198 local fail = `fail' + 1
capture nwsbm g1 g2, model(gaussian) blockvar commonvar
if _rc != 198 local fail = `fail' + 1
capture nwsbm g1 g2, model(gaussian poisson) commonvar
if _rc != 198 local fail = `fail' + 1
capture nwsbm g1, model(gaussian) commonvar
if _rc != 198 local fail = `fail' + 1
quietly nwsbm g1 g2, model(gaussian) blocks(3) seed(7) nodisplay
if abs(e(ICL) - scalar(__icl0)) > 1e-12 {
	di as error "default fit changed"
	local fail = `fail' + 1
}
if `fail' == 0 di as result "PASS multiplex Gaussian layers agree with R"
else {
	di as error "FAIL: `fail' checks failed"
	exit 9
}
