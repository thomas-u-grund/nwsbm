* multiplex Gaussian variance structures and the dependent-layers model, made-up networks (40 actors, two planted blocks)
clear all
set linesize 90
set seed 20261207
local n 40
local m = `n'*(`n'-1)/2
set obs `m'
generate int i = 1
generate int j = 2
local k 0
forvalues a = 1/`=`n'-1' {
	forvalues b = `=`a'+1'/`n' {
		local ++k
		quietly replace i = `a' in `k'
		quietly replace j = `b' in `k'
	}
}
generate byte same = (i <= 20) == (j <= 20)
generate double u = rnormal()
generate double g1 = cond(same, 1, -1) + 0.5*rnormal()
generate double g2 = cond(same, 2, 0) + 1.5*rnormal()
generate byte l1 = runiform() < cond(same, 0.55, 0.10)
generate byte l2 = runiform() < cond(same, 0.55, 0.10)
* the second layer repeats the first one for most ties: dependent layers
replace l2 = l1 if runiform() < 0.6
preserve
nwfromedge i j g1, name(g1) undirected
restore
preserve
nwfromedge i j g2, name(g2) undirected
restore
preserve
nwfromedge i j l1, name(l1) undirected
restore
preserve
nwfromedge i j l2, name(l2) undirected
restore
log using out/mx13_blockvar.txt, text replace
nwsbm g1 g2, model(gaussian) blockvar maxblocks(3) seed(1) nodisplay
estat icl
matrix list e(sigma2_1), format(%7.3f)
matrix list e(sigma2_2), format(%7.3f)
nwsbm g1 g2, model(gaussian) commonvar maxblocks(3) seed(1) nodisplay
display "commonvar: ICL " %9.2f e(ICL) ", Q = " e(Q)
log close
log using out/mx13_dependent.txt, text replace
nwsbm l1 l2, maxblocks(3) seed(1) nodisplay
display "independent layers: ICL " %9.2f e(ICL) ", Q = " e(Q)
nwsbm l1 l2, maxblocks(3) seed(1) dependent
matrix list e(pi00), format(%6.3f)
matrix list e(pi11), format(%6.3f)
nwsbm g1 g2, model(gaussian) dependent blocks(2) seed(1) nodisplay
matrix list e(Sigma), format(%7.3f)
capture estat gof
display "estat gof after a dependent fit: r(" _rc ")"
log close
log using out/mx13_errors.txt, text replace
capture nwsbm g1 g2, model(gaussian) blockvar commonvar blocks(2)
display "blockvar with commonvar: r(" _rc ")"
capture nwsbm g1 g2, model(gaussian) dependent blockvar blocks(2)
display "dependent with blockvar: r(" _rc ")"
capture nwsbm g1 g2, model(gaussian) dependent selfloops blocks(2)
display "dependent with selfloops: r(" _rc ")"
capture nwsbm l1 l2 g1, model(bernoulli bernoulli gaussian) dependent blocks(2)
display "dependent, mixed families: r(" _rc ")"
log close
