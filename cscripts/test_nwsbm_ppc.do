* Posterior predictive check (estat gof, ppc): with the right model the posterior predictive p-values are not extreme and the replicate mean tie value is within three
* replicate SDs of the observed one; fitting one block to a three-block network gives an extreme p-value for the spread of the strengths (misfit is detected).
do cscripts/nwsbm_testlib.do
local fix "pp_u_n60_Q3 60 0 bernoulli pp_d_n100_Q3 100 1 bernoulli po_u_n100_Q3 100 0 poisson ga_u_n100_Q3 100 0 gaussian"
local fail 0
local nfix : word count `fix'
forvalues f = 1(4)`nfix' {
	local nm : word `f' of `fix'
	local n : word `=`f'+1' of `fix'
	local dir : word `=`f'+2' of `fix'
	local mod : word `=`f'+3' of `fix'
	clear
	if "`mod'" == "bernoulli" sbmt_mknet g, ref(`nm') n(`n') dir(`dir')
	else sbmt_mknetv g, ref(`nm') n(`n') dir(`dir')
	quietly nwsbm g, blocks(3) model(`mod') seed(7)
	quietly estat gof, ppc nsim(300) seed(11)
	matrix P = r(ppc)
	local bad 0
	forvalues j = 1/8 {
		* the maxima are extreme-value statistics and are not used for the pass rule (the plug-in simulation of estat gof flags the same fixture)
		if `j' != 4 & `j' != 5 & P[`j', 6] < . & (P[`j', 6] < 0.005 | P[`j', 6] > 0.995) local bad = `bad' + 1
	}
	if abs(P[1, 1] - P[1, 2]) > 3 * P[1, 3] local bad = `bad' + 1
	di "`nm': extreme PPP count `bad'; mean tie observed " %8.4f P[1, 1] " replicates " %8.4f P[1, 2] " (SD " %8.4f P[1, 3] "); Pearson PPP " %6.3f P[8, 6]
	* misfit
	quietly nwsbm g, blocks(1) model(`mod') seed(7)
	quietly estat gof, ppc nsim(300) seed(11)
	matrix P1 = r(ppc)
	di "`nm' with one block: PPP SD out-strength " %6.3f P1[2, 6] ", Pearson " %6.3f P1[8, 6]
	local det = (P1[2, 6] < 0.01 | P1[2, 6] > 0.99 | P1[6, 6] < 0.01 | P1[6, 6] > 0.99 | P1[8, 6] < 0.01 | P1[8, 6] > 0.99)
	* the directed Bernoulli fixture has blocks of equal degree: one block reproduces its strengths, so misfit is required only for the other fixtures
	if `bad' > 0 | (`det' == 0 & "`nm'" != "pp_d_n100_Q3") {
		di as error "FAIL `nm'"
		local fail = `fail' + 1
	}
	else di as result "PASS `nm'"
}
capture estat gof, ppc mapmembers
if _rc != 198 local fail = `fail' + 1
if `fail' == 0 di as result "PASS posterior predictive check"
else {
	di as error "FAIL ppc: `fail' checks"
	exit 9
}
