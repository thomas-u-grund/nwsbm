# Changelog

## [1.4.1] - 2026-12-10

### Fixed

- The Linux plugin now loads on older Linux distributions (Ubuntu 18.04 and 20.04, Debian 10 and 11, RHEL 7 and 8, and later). The plugin of the previous release needed a newer system library (glibc 2.34) and failed to load on these systems. No change to the code or to any result; macOS and Windows plugins are unchanged.
- When the plugin is missing or cannot be loaded, the error now shows Stata's own message about the load failure and tells how to compile the plugin on your own computer (`nwinstall, buildplugin(nwsbm)`, which needs a C compiler and, for nwsbm, nwcommands 3.53.1 or later; a link to the instructions on the website) instead of only asking for a reinstall.

## [1.4.0] - 2026-12-09

Summary: node covariates of the block memberships, the multipartite model, and two-mode layers in the multiplex and dependent fits. nwsbm now covers all model configurations of R `sbm` 1.0.0 that are listed in the manual, with the deliberate deviations noted below.

### Results that change

None: all additions are opt-in and fits that ran under 1.3.1 give the same numbers.

### Added

- `nodecovariates()`, `nodecovariates2()` and `noconstant`: node variables shape the prior probability of the blocks (multinomial logit; R `sbm` `nodesCovariates`), one-mode and two-mode, also with dyadic covariates. ICL equals R `sbm` (fixtures `dev/ref/nc_*`, `cscripts/test_nwsbm_nodecov.do`). A constant is added unless `noconstant` is given (R takes the design as given). Plugin protocol 7.
- `dependent` with two-mode layers (two Bernoulli layers or any number of Gaussian layers on the same two groups): new native engine (plugin code 23, `native/sbm_multidep2.inc`), `estat icl`, `generate()`; ICL, memberships and covariance agree with R `sbm` `estimateMultiplexSBM(dependent = TRUE)` (`dev/ref_multidep2.R`, `cscripts/test_nwsbm_multidep2.do`). For Gaussian layers the ICL reproduces the PL of `blockmodels`, whose quadratic mean term leaves out the pairs with the same position in both modes.
- Dialog `nwsbm.dlg`: node covariates and several networks with `groups()`; dialog assembly test cases for them.
- Manual: sections on node covariates, multipartite and two-mode multiplex fits, and their validation.
- Multipartite model and multiplex of two-mode layers: `nwsbm net1 net2 ..., groups(...)`, new native engine (plugin code 25, `native/sbm_multip.inc`), families bernoulli, poisson and gaussian (`blockvar`), directed and undirected one-mode networks, `estat icl`, `estat blocks`, `generate()`. ICL, memberships and block parameters agree with R `sbm` (GREMLINS) at fixed numbers of blocks (`dev/ref_multipartite.R`, `cscripts/test_nwsbm_multipartite.do`). The numbers of blocks are searched on the full grid, not by R's forward-backward path.

### Fixed

- `nodisplay` no longer stops multiplex, dependent-layer and dynamic fits with an error (tests `test_nwsbm_multiplex`, `test_nwsbm_dynnodisplay`).
- The output of a multiplex Gaussian fit with one variance for all layers stopped with r(509) when the calling do-file had set `version 15` or older. It now runs under any version.

## [1.3.1] - 2026-12-08

### Fixed
- Help files: source lines longer than 200 characters are broken (the help Viewer cuts text from about column 245, so options tables and paragraphs ran together); the text is unchanged. No change to the code.

## [1.3.0] - 2026-12-07

Summary: the multiplex model gets the Gaussian variance structures and the dependent-layers model of R `sbm`: `blockvar`, `commonvar` and `dependent`. nwsbm now covers 24 of the 28 model configurations of R `sbm` 1.0.0.

### Results that change

None for the new options, which are opt-in, and none for the fits that ran under 1.2.1 with the option `selfloops` and positive Gaussian block means. Fixed-seed fits of one-mode (Bernoulli, Poisson, Gaussian, block variances), two-mode, covariate and multiplex models (13 networks, 780 numbers: ICL, J, PL, H and the number of parameters at every Q) are bit-identical to 1.2.1 (`dev/identity_run.do`). Two corrections. (1) A multiplex fit without the option `selfloops` left the diagonal out of the data according to the help, but the code always counted it as observed zeros (the option typed by the user was lost); now the diagonal is left out unless `selfloops` is given, so multiplex fits without `selfloops` change (more precisely: they now use the data the help describes; with `selfloops` nothing changes). (2) In a multiplex fit with a Gaussian layer the block means were clamped to at least 1e-9 (the clamp of the Bernoulli and Poisson families), so a Gaussian layer with a negative block mean gave wrong means, variances and ICL; Gaussian block means are no longer clamped. Gaussian multiplex fits whose block means are all positive are unchanged.

### Added
- `nwsbm net1 net2 ..., model(gaussian ...) blockvar`: every Gaussian layer gets a variance for every pair of blocks (R `sbm` `estimateMultiplexSBM`, which goes through GREMLINS), `e(sigma2_1)`, `e(sigma2_2)`, ...; the default (one variance per layer) is unchanged. Equal to R: same Q, ARI 1, ICL equal to a relative 4e-8 at the selected Q on four fixtures (two and three Gaussian layers, undirected and directed, Gaussian with Bernoulli), block means and variances within 5e-5 (test `cscripts/test_nwsbm_multigauss.do`, reference `dev/ref_multiplex_gauss.R`).
- `commonvar`: one Gaussian variance for all layers, estimated from the pooled residual sum of squares (the model `BM_gaussian_multivariate_independent_homoscedastic` of R `blockmodels`, with its ICL and its clamping of the memberships). Same Q, ARI 1, ICL equal to a relative 4e-8 on three fixtures, means and variance within 5e-5 (same test).
- `dependent`: layers that are not independent given the blocks, as R `sbm` `estimateMultiplexSBM(dependent = TRUE)`: exactly two Bernoulli layers (four joint tie patterns per pair of blocks, `e(pi00)`, `e(pi01)`, `e(pi10)`, `e(pi11)`) or any number of Gaussian layers (mean vector per pair of blocks and one covariance matrix `e(Sigma)`); undirected and directed. Same Q, ARI 1, ICL equal to a relative 4e-8 at the selected Q on six fixtures (two Bernoulli layers undirected and directed; two and three Gaussian layers undirected and directed; n = 60 to 90, Q = 2 or 3), block probabilities and means within 5e-5, covariance matrix within 1e-5 relative (test `cscripts/test_nwsbm_multidep.do`, reference `dev/ref_multidep.R`). As in R, a missing tie counts as 0 and as observed; `estat fitted`, `simulate`, `gof` and `bootstrap` stop with an error after a dependent fit. Needs the rebuilt plugin (code 22, new source file `native/sbm_multidep.inc`; the plugin protocol is 6).
- With `blockvar`, `commonvar` and `dependent` the diagonal of the layers is left out of the data unless `selfloops` is given (see GOTCHA.md on the option `selfloops` of the older multiplex fits).

## [1.2.1] - 2026-12-07

### Fixed
- The package file lists all source files of the plugin. Before, `net install` did not deliver `sbm_dyn.inc` and `sbm_multi.inc`, so building the plugin on your own computer from the installed files failed. No results change.

## [1.2.0] - 2026-12-06

Summary: nwsbm now fits multiplex and dynamic block models, zero-inflated Poisson and Gaussian block models (one-mode and two-mode), degree correction with covariates (also two-mode), and has `icl(exact)` for the Poisson and Gaussian models, a parametric bootstrap, simulation, fitted values and goodness-of-fit and posterior predictive checks after almost all fits.

### Results that change

None. Every call that ran under 1.1.2 gives the same result; the reference tests against R `sbm`, `blockmodels` and `greed` pass unchanged. Calls that stopped with an error under 1.1.2 (for example `icl(exact)` with `model(poisson)` or `model(gaussian)`, `degreecorrected` with covariates, `estat` commands after a multiplex fit) now run.

### Added
- `estat gof, ppc` after degree-corrected, covariate, covariate-degree-corrected, zero-inflated and multiplex fits (memberships from the posterior, parameters at the estimates; `cscripts/test_nwsbm_ppc2.do`). No counterpart in R.
- `model(zigaussian)` (zero-inflated Gaussian), two-mode `model(zipoisson)`/`model(zigaussian)`, and two-mode `degreecorrected` with covariates (Poisson; row and column weights). One block equals the independent ML/`glm` fit; planted blocks recovered; exact enumeration on 8 actors (`cscripts/test_nwsbm_zi2.do`). No counterpart in R.
- `estat fitted`, `simulate`, `gof` and `bootstrap` after degree-corrected, covariate (also degree-corrected) and zero-inflated fits; `estat fitted`, `simulate`, `gof` after multiplex (per layer) and dynamic (per wave) fits (`cscripts/test_nwsbm_estat2.do`).
- `degreecorrected` with covariates for `model(poisson)` on one-mode networks (actor weights estimated with the block rates and the coefficients). No counterpart in R; the one-block fit equals a Poisson `glm` with sender and receiver effects to 1e-7, and planted blocks are recovered (test `cscripts/test_nwsbm_dccov.do`, reference `dev/ref_dccov.R`).
- `model(zipoisson)`: zero-inflated Poisson block model for one-mode count networks (structural-zero probability and Poisson rate per pair of blocks, `e(zeroprob)`, `e(pi)`). No counterpart in R `sbm`; verified against independent ML fits, the exact marginal likelihood of a tiny network and planted recovery (test `cscripts/test_nwsbm_zip.do`, reference `dev/ref_zip.R`). Needs the rebuilt plugin.
- `icl(exact)` for the Gaussian model with dyadic covariates (one-mode, common variance): closed-form integral over block means, coefficients and variance; verified against an independent marginal-likelihood computation to 1e-8 (test `cscripts/test_nwsbm_exactgcov.do`, reference `dev/ref_exact_gcov.R`). No counterpart in R.
- `estat bootstrap` after a fit with covariates: parametric bootstrap standard errors of the coefficients (test `cscripts/test_nwsbm_bootcov.do`). No counterpart in R `sbm`.
- `estat gof, ppc`: full posterior predictive check (memberships and block parameters drawn from the posterior, replicated networks, seven statistics plus a Pearson discrepancy, posterior predictive p-values; test `cscripts/test_nwsbm_ppc.do`). No counterpart in R `sbm`.
- Dynamic block model: `nwsbm wave1 wave2 ..., dynamic [fixedparam]` fits a Markov chain of block memberships over waves of a binary network (directed or undirected), as R `dynsbm`; `generate(stub)` stores the block of every actor per wave. Equal to `select.dynsbm`: same Q, ICL to 7 digits at the selected Q, ARI 1 in every wave on two fixtures, and the same ICL with `fixedparam` (test `cscripts/test_nwsbm_dynamic.do`, reference `dev/ref_dynsbm.R`). Needs the rebuilt plugin (code 30).
- Multiplex block model: `nwsbm net1 net2 ...` fits several one-mode networks on the same actors with shared blocks, one block parameter matrix per layer and one family per layer (`model(bernoulli poisson ...)`); option `selfloops`. Equal to R `sbm` `estimateMultiplexSBM` (independent layers): same Q, ARI 1, ICL to 6 digits on three fixtures including directed and mixed families (test `cscripts/test_nwsbm_multiplex.do`, reference `dev/ref_multiplex.R`). Needs the rebuilt plugin (macOS built; Linux and Windows from CI).
- `estat bootstrap`: parametric bootstrap standard errors and percentile limits of the block parameters and block proportions, with the memberships estimated afresh in every replicate. On a planted network they equal the binomial standard errors of the known partition within 13 percent (test `cscripts/test_nwsbm_boot.do`).
- `icl(exact)` for `model(poisson)` without degree correction and `model(gaussian)` with one common variance (one-mode, no missing ties): the exact ICL of the fitted partition with conjugate priors (stated in the help), equal to a numerical integration in R to 5 digits (test `cscripts/test_nwsbm_exactvalued.do`, reference `dev/ref_exact_valued.R`). Not with `greedy`. Needs the rebuilt plugin (macOS built; Linux and Windows from CI).
- `estat fitted` (expected tie values as a valued network), `estat simulate` (networks drawn from the fitted model) and `estat gof` (observed network against simulated ones: tie value, strength, transitivity, reciprocity), for one-mode fits without covariates and without degree correction. The fitted values equal R `sbm` `predict()` (test `cscripts/test_nwsbm_post.do`, reference `dev/ref_pred.R`).

## [1.1.2] - 2026-12-01

Help files only. No command and no result changes.

### Fixed

- The examples in the help files run on their own: each help file's examples work from top to bottom in a new session,
  loading or creating the data they use.
- The help files end with the same sections in the same order: stored results, references, how to compile the plugin and
  rebuild the Mata library, manual, version, author and see also. Shorter help files point to the main one.

## [1.1.1] - 2026-11-29

### Fixed
- On data that were not in node order (after `sort` or `merge`), node variables were read or written row by row:
  `generate()` put block labels on the wrong rows, and `nwsbmplot` could label the wrong nodes. The rows are now
  matched to the nodes by name. Test `cscripts/test_nwsbm_rowalign.do`.

## [1.1.0] - 2026-11-23
- **Results that change.** The default number of random starts for the plain one-mode Bernoulli model (no covariates, no degree correction, no `icl(exact)`) with up to 500 actors is now `restarts(2)` instead of `restarts(10)`. Fits of such networks with default settings can therefore differ from earlier versions (the random starts are seed-dependent). `restarts(10)` reproduces the earlier default. All other models (Poisson, Gaussian, covariates, degree correction, two-mode, `icl(exact)`) and networks above 500 actors keep their defaults and their results.
- Speed: about 2 times faster for the networks affected (55% of the computing time in the grid below, 2.2 times faster in an independent replication). The spectral, split and merge starts and the merge pass are unchanged.
- Evidence: in a simulation of 1,056 networks (50 to 500 actors, directed and undirected, 2 to 8 planted blocks, strong to very weak block structure) 2 random starts selected the same number of blocks as 10 in 99.7% of the networks, an ICL within 0.5 of it in 99.9% (largest loss 0.56) and the same partition quality (mean adjusted Rand index to the planted blocks 0.4336 against 0.4343). An independent replication on 192 planted-block networks gave the same number of blocks and the same ICL for 2 and for 20 restarts in all 192.
- `fast` (at most two random starts and no merge pass) is about 5 times faster but is less reliable: in 5 of the 192 networks its ICL was lower by more than 0.5 (largest loss 10.1). It is not the default; use it only for large networks where time matters, and check the result against a fit without it.
- Help and manual state the new default (the manual is relabelled series 1.1 and its listings are regenerated). Test `cscripts/test_nwsbm_restarts.do`; the simulation grid is in `dev/restarts/`.

Tested on macOS with Stata 17 BE. Linux replicated the restarts comparison. Windows and Stata 18 not run.

## [1.0.2] - 2026-11-20
- Fixes: the line "Lower bound J" of the header wrapped at `set linesize 80`; the header of `estat icl` is shorter and no longer wraps. `maxblocks(0)` used to mean the default silently; it is now an error, r(198), "maxblocks() must be a positive integer".
- Help: the printed ICL is the approximation of `blockmodels` and `sbm`, `icl(exact)` can prefer another number of blocks, and the ICL of a given number of blocks depends slightly on the seed.
- Test `cscripts/test_nwsbm_errors.do` (`maxblocks(0)`) and `cscripts/test_nwsbm_linesize.do` (no wrapped line at linesize 80).

Tested on macOS with Stata 17 BE: the dialog assembly test, `test_nwsbm_plots`, `test_nwsbm_errors` and the new `test_nwsbm_linesize`. On Linux (Ubuntu 22.04) and Windows 11 (both StataNow 19.5 MP): all test files pass. Stata 18 not run.

## [1.0.1] - 2026-11-20
- The dialog test `tools/dlg_assembly_test.py` checks the command that `nwsbmplot.dlg` builds (`type()`, `name()`, `saving()`, `export()`).

Tested on macOS with Stata 17 BE, on Linux (Ubuntu 22.04) and on Windows 11 (both StataNow 19.5 MP): dialog assembly test, `test_nwsbm_plots` and `test_nwsbm_errors`. Stata 18 on the Mac: not run.

## [1.0.0] - 2026-11-20
- Fixes: the default titles of `nwsbmplot` types matrix, expected, icl and blocks were drawn with literal quotation marks; a title given with its own options, `title("x", size(large))`, is black too unless it carries `color()`. Test in `cscripts/test_nwsbm_plots.do` (the default title gives the same picture as the same title given explicitly).
- Fixes: `nwsbmplot, export(file, options)` failed with "invalid replace"; the options are now passed to `graph export` (also with `name()`).
- `nwsbmplot`: titles, subtitles, axis titles and legend titles are black by default (a twoway option still overrides); `title("")` (or a blank title) draws no title, in every plot type; new options `blocklabels(list)` (names of the blocks on the axes, in the membership legend and on the block-graph nodes), `actorlabels(varname)` (actor names on the axes of matrix and expected and under the membership bars, up to 40 actors), `linecolor()` (block lines of matrix and expected, gray `gs8` by default instead of red), `nolegend` (icl, membership); the matrix and expected plots have the default axis titles "block of sender" / "block of receiver" ("block of mode 1" / "block of mode 2"). Tests in `cscripts/test_nwsbm_plots.do`. The Mata library has the new helper `SbmActLab` (rebuilt with Stata 17).
- Fixes: `nwsbmplot, type(icl)`: the legend is drawn with a wider margin (two rows below the plot, or at the right for two-mode fits) so that no label runs over the frame of the legend box (checked in `test_nwsbm_plots`).
- Fixes: `nwsbmplot, type(matrix) shade` drew thin strips instead of shaded block rectangles (every rectangle is now drawn with its own width); the two-mode `estat icl` header reads "Blocks" (the rows are labelled "Q1 x Q2"); the help file now says that the rows of the two-mode matrix plot are the actors of mode 1 and the columns those of mode 2 (as drawn). Tests in `cscripts/test_nwsbm_plots.do`.
- First stable release: the syntax, the stored results and the options are kept from here on within 1.x.
- `nwsbmplot` new plot types: `type(icl)` (ICL against the number of blocks, the selected number marked; with `icl(exact)` the exact ICL plus the `blockmodels` ICL on a second axis; two-mode: one line per number of blocks of mode 2), `type(expected)` (posterior expected tie values T1 pi T2' by block, eight grey levels), `type(membership)` (stacked bars of the membership probabilities, ordered by block and certainty; two-mode: one panel per mode); aliases `type(data)` = `matrix` and `type(meso)` = `blocks` as in R `sbm`.
- `nwsbmplot` new options: `sort` (actors within a block by decreasing certainty, matrix and expected), `colors()` (block colours: `default`, `gray` or a list of colours), `export()` (graph export by extension). Directed block graphs: arrowheads now end at the rim of the nodes and the two directions of a pair run side by side.
- Dialog `nwsbmplot.dlg` has the new plots and options. New test `cscripts/test_nwsbm_plots.do`.
- Mata library rebuilt (new helpers `sbm_perm`, `sbm_axes`, `SbmPlotExpected`, `SbmPlotMember`; `SbmPlotMatrix` has a `sort` argument): after merging with other branches that change the library, rebuild it with Stata 17.
- `estat icl` stars the cell the fit selected (`e(Q)`, `e(Q2)`). It used to find the largest ICL itself through a rounded macro value, so with exactly tied cells (common with `icl(exact)`, where a fit with empty blocks has the partition of a fit with fewer blocks; e.g. the degree-corrected model on the Southern women with `maxblocks(4 4)`) it could star a different cell (4 x 1) than the fit's own table (1 x 1). The tie rule is now one documented rule: cells within 1e-9 of the largest ICL tie and the first row of the table wins (smaller Q, for two-mode networks the smaller Q1 and then the smaller Q2). Fit results are unchanged.
- Test `cscripts/test_nwsbm_icltie.do` (data `dev/ref/davis_matrix.csv`).

## [0.4.0] - 2026-11-19
- Degree-corrected two-mode model: `degreecorrected` with `model(poisson)` now also fits two-mode networks (the degree-corrected latent block model, R `greed` `DcLbm`); `icl(exact)` gives the exact ICL of `greed` for it (the terms that do not depend on the partition are left out, as in `greed`).
- Standard errors of the covariate coefficients: `e(se_beta)` and `e(V_beta)` (inverse information of the coefficients with the block parameters profiled out, conditional on the estimated memberships); the coefficient table shows standard errors, z, p-values and confidence intervals. The R packages give none.
- Faster Bernoulli covariate model: tabulated logistic terms, one pass over the cells for both sides of a two-mode network and for directed networks, one visit per pair for undirected networks; 2.5 to 3 times faster (n = 100: 5.6 to 2.2 s, n = 200: 18.2 to 6.3 s for `maxblocks(5)`, one thread) with the same ICL to 1e-8 relative.
- `greedy` (with `icl(exact)`): greedy node swaps and merges on the exact ICL, as the hybrid search of `greed`; for the Bernoulli SBM, the degree-corrected Poisson SBM and the degree-corrected two-mode model. The result is never below the plain exact ICL; memberships are hard.
- `blockvar`: Gaussian model with a variance for every pair of blocks (`e(sigma2_block)`; `e(sigma2)` is the pooled residual variance); not in R `blockmodels`.
- `orderblocks`: blocks numbered by decreasing size.
- Dialog `nwsbm.dlg`: block variances, criterion, greedy search, order blocks.
- Checked: standard errors against logit / poisson / regress (one block, 1e-8 relative or better; two-mode too) and against the regression on block-pair dummies at the hard partition (within 1 percent); degree-corrected two-mode against greed 0.6.2 on 3 fixtures (same numbers of blocks, ARI 1, exact ICL to 5e-8 relative); greedy against greed on 8 fixtures; block variances against the planted values and the empirical block statistics; the earlier fixtures against R `sbm` and `greed` unchanged. macOS, Stata 17 and 18; Linux and Windows plugins are built by the workflow.

## [0.3.0] - 2026-11-19
- Dyadic covariates for the Bernoulli, Poisson and Gaussian models, one-mode (undirected, directed) and two-mode: `covariates(netlist)` (networks of the session), `absdiff(varlist)`, `same(varlist)`, `signeddiff(varlist)` (from node variables). Link (logit, log, identity) of the mean = block parameter + coefficients x covariates; coefficients in `e(beta)`, number in `e(ncov)`, names in `e(covariates)`; the coefficients count in the ICL. The plugin holds dense n x n matrices (Poisson and Gaussian: n^2 Q per sweep, closed-form or Newton M step on the coefficients with the block parameters profiled out; Bernoulli: n^2 Q^2 per sweep, joint Newton M step with line search, starts screened at a loose tolerance and the selected fits polished). Not with `degreecorrected` or `icl(exact)`.
- `restarts()` default depends on the size of the network: 10 up to 500 actors, 4 up to 1500, 2 above; at most 4 for the Bernoulli model with covariates. `e(restarts)` holds the number used.
- Dialog `nwsbm.dlg`: covariate fields; restarts is a field (blank = default).
- Checked: agreement with R `sbm` 1.0.0 / `blockmodels` 1.2.1 on 9 fixtures with covariates (same Q, ARI 1, ICL to 5e-8 relative, coefficients to 3e-5; Bernoulli two-mode excepted, see below), one-block fits against `glm`/`lm`, recovery of planted partitions and coefficients, error paths. Deviations from R: R's Bernoulli and Poisson covariate models treat missing ties as zeros (nwsbm leaves them out); R's Bernoulli two-mode covariate model reports a PL above the maximal log likelihood (nwsbm reports the true value); `sbm` uses an approximate Bernoulli covariate estimator by default (`fast = TRUE`), nwsbm matches the exact one.
- Timing of the 0.2.0 single-thread path re-measured next to 0.1.0 on the same machine and load: identical (no slowdown).
- Run so far (macOS only): see the test logs; Linux and Windows not run.

## [0.2.0] - 2026-11-19
- Edge models: `model(poisson)` for counts and `model(gaussian)` for real-valued ties (shared variance estimated, or fixed with `sigma2(#)`), for undirected and directed one-mode networks; objective and ICL as in R `blockmodels`/`sbm` (Poisson includes the log-factorial term, Gaussian one extra parameter for the variance).
- `degreecorrected` (with `model(poisson)`): degree-corrected block model (Karrer and Newman 2011) with the degree parameters profiled out (proportional to the observed degrees).
- Two-mode networks: the latent block model, `blocks(#1 #2)` or `maxblocks(#1 #2)` / `minblocks(#1 #2)` (blocks of mode 1 and mode 2), Bernoulli, Poisson and Gaussian; results `e(Q1)`, `e(Q2)`, `e(alpha2)`, `e(blocksize2)`, `e(pi)` (block of mode 1 by block of mode 2).
- `icl(exact)`: the exact ICL of R `greed` (conjugate priors) for the Bernoulli model and the degree-corrected Poisson model of one-mode networks without missing ties; the table keeps the criterion of `blockmodels` in `e(ICLbm)`.
- `threads(#)`: the starts of one number of blocks are evaluated by independent threads (default one per core); the result does not depend on the number of threads. `fast`: at most two random starts and no merge pass.
- `estat icl` and `estat blocks` after a fit; `nwsbmplot` (blocked adjacency matrix, block graph) with dialog `nwsbmplot.dlg`; `nwsbm.dlg` has the new options.
- Not in this version: covariates (see TODO), multiplex and dynamic networks.
- Run so far (Stata 17 BE on macOS only): agreement with R sbm 1.0.0 for Poisson and Gaussian (6 fixtures, undirected, directed, missing ties) and for two-mode networks (4 fixtures), with greed 0.6.2 for the degree-corrected model and the exact ICL, recovery of planted partitions, error paths, timing. Not run: Stata 18/19, Windows, Linux.

## [0.1.0] - 2026-11-19
- First version: `nwsbm netname, blocks() maxblocks() minblocks() model(bernoulli) seed() restarts() generate() replace` fits the Bernoulli stochastic block model (undirected = blockmodels `SBM_sym`, directed = `SBM`) by variational EM in the native plugin `sbm_vem`; missing ties are masked. ICL as in R `blockmodels`/`sbm` (expected complete-data log likelihood minus the BIC-type penalties, the entropy is not added). Starts: spectral clustering of the residual matrix (subspace iteration, k-means), splits of the (Q-1) solution, merges of the (Q+1) solution, `restarts()` random starts. Results in `e()` (ICL table, connectivity matrix `e(pi)`, block proportions and sizes), memberships and probabilities by `generate()`.
- Dialog box `nwsbm.dlg` (menu entry Statistical Models in the core menu, opens with `db nwsbm`): network, blocks, maxblocks, minblocks, model, restarts, seed, generate and replace.
- Not in this version: Poisson/Gaussian edges, degree correction, latent block model (two-mode), covariates, plots, `estat`.
- Run so far (Stata 17 BE on macOS only): agreement with R sbm 1.0.0 on 8 fixtures (same Q, ARI 1.0, ICL equal to 1e-5 at the selected Q), recovery of planted partitions, error paths, missing plugin, timing against R. Not run: Stata 18/19, Windows, Linux (plugins for Linux and Windows are built by the workflow in `.github/workflows`).
