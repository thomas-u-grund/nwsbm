* multiplex fit: the diagonal is left out of the data unless selfloops is given
do cscripts/nwsbm_testlib.do
set seed 11
local n 40
forvalues k = 1/2 {
	matrix A`k' = J(`n', `n', 0)
	forvalues i = 1/`n' {
		forvalues j = 1/`n' {
			local blk = (ceil(`i'/20) == ceil(`j'/20))
			if runiform() < cond(`blk', .3, .05) | `i' == `j' matrix A`k'[`i', `j'] = 1
		}
	}
}
nwset, mat(A1) name(la) undirected
nwset, mat(A2) name(lb) undirected
nwsbm la lb, maxblocks(3) seed(3) generate(m1) replace
local i1 = e(ICL)
nwsbm la lb, maxblocks(3) seed(3) selfloops generate(m2) replace
local i2 = e(ICL)
display "icl without " `i1' " with " `i2'
assert reldif(`i1', `i2') > 1e-6
display "PASS multiplex: selfloops changes the data (diagonal ignored by default)"
