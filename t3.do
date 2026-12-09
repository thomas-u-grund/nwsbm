do cscripts/nwsbm_testlib.do
sbmt_mkcov d1, file("$SBM_REPO/dev/ref/md2_gg_net1.csv") dir(2)
sbmt_mkcov d2, file("$SBM_REPO/dev/ref/md2_gg_net2.csv") dir(2)
nwsbm d1 d2, model(gaussian) dependent blocks(2 2) seed(7) nodisplay
di "PL " e(PL) " H " e(H) " npar " e(npar) " ICL " e(ICL)
matrix list e(pi1)
matrix list e(Sigma)
