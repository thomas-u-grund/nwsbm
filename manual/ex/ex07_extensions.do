* multiplex and dynamic block models, zero-inflated models, covariates with degree correction, and the estat commands after the fit
clear all
set linesize 90
nwwebuse lazega, nwclear
nwgenerate ties3 = lazega_adv + lazega_cow + lazega_fr
log using out/ext_multiplex.txt, text replace
nwsbm lazega_adv lazega_cow lazega_fr, maxblocks(5) seed(20261120) generate(mx) replace
estat icl
matrix list e(pi1), format(%6.3f)
log close
log using out/ext_multiplex_gof.txt, text replace
estat gof, nsim(200) seed(1)
log close
log using out/ext_zi.txt, text replace
nwsbm ties3, model(poisson) maxblocks(4) seed(20261120) nodisplay
display "Poisson:                ICL " %10.2f e(ICL) ", Q = " e(Q)
nwsbm ties3, model(zipoisson) maxblocks(4) seed(20261120)
matrix list e(zeroprob), format(%6.3f)
log close
log using out/ext_dccov.txt, text replace
nwsbm lazega_fr, model(poisson) degreecorrected same(office) absdiff(seniority) blocks(2) seed(20261120)
log close
log using out/ext_exactcov.txt, text replace
nwsbm ties3, model(gaussian) blocks(2) seed(20261120) same(office) icl(exact) nodisplay
display "exact ICL with the covariate: " %10.2f e(ICL) "; coefficient of same_office: " %6.3f el(e(beta), 1, 1)
log close
nwsbm lazega_fr, blocks(3) seed(20261120) same(office) generate(m1) replace nodisplay
log using out/ext_estat.txt, text replace
estat fitted, generate(fr_hat) replace
display "mean expected tie value: " %7.4f r(mean)
estat simulate, generate(fr_sim) nsim(3) seed(1) replace
estat gof, nsim(200) seed(1)
estat gof, ppc nsim(200) seed(1)
estat bootstrap, reps(50) seed(1)
log close
nwwebuse klas12b, nwclear
log using out/ext_dynamic.txt, text replace
nwsbm klas12b_wave1 klas12b_wave2 klas12b_wave3 klas12b_wave4, dynamic maxblocks(3) seed(20261120) generate(dyn) replace
matrix list e(trans), format(%6.3f)
estat fitted, generate(dyn_hat) replace
log close
