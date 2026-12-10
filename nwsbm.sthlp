{smcl}
{* *! version 1.4.1  10dec2026 author: Thomas Grund}{...}


{title:Title}

{p2colset 9 17 24 2}{...}
{p2col :nwsbm  {hline 2}}Stochastic block models for networks, fitted by variational EM{p_end}
{p2colreset}{...}


{title:Syntax}

{p 8 16 2}
{cmd:nwsbm} {it:netname} [{cmd:,} {it:options}]

{p 8 16 2}
{cmd:nwsbm}  [{cmd:,} {opt gen:erate(stub)} {opt replace}]  (replay after a fit)

{p 8 16 2}
{cmd:nwsbm version}

{pstd}
{it:netname} is a network of the nwcommands family: a one-mode network (undirected or directed, binary or valued) or a two-mode network. Self-loops of a one-mode network are ignored; ties with a
missing value are left out of the likelihood. The network's own flag decides between the undirected model (one symmetric connectivity matrix) and the directed model, and between the one-mode and the
two-mode (latent block) model.

{synoptset 28 tabbed}{...}
{synopthdr}
{synoptline}
{synopt :{opt block:s(#)}}fit exactly this number of blocks; two numbers, {cmd:blocks(}{it:#1 #2}{cmd:)}, for a two-mode network (blocks of mode 1 and of mode 2){p_end}
{synopt :{opt maxb:locks(#)}}fit every number of blocks from {opt minblocks()} to this value (a positive integer) and select by ICL; default {cmd:min(10, actors)} when {opt blocks()}
is not given; two
numbers for a two-mode network (all pairs are fitted){p_end}
{synopt :{opt minb:locks(#)}}smallest number of blocks fitted with {opt maxblocks()}; default {cmd:1}; two numbers for a two-mode network{p_end}
{synopt :{opt mod:el(name)}}tie model: {cmd:bernoulli} (default; ties 0 or 1), {cmd:poisson} (non-negative integer counts), {cmd:zipoisson} (zero-inflated Poisson counts),
{cmd:gaussian} (real values)
or {cmd:zigaussian} (zero-inflated Gaussian){p_end}
{synopt :{opt degree:corrected}}degree-corrected block model; with {cmd:model(poisson)}, one-mode and two-mode networks{p_end}
{synopt :{opt sig:ma2(#)}}fix the variance of the Gaussian model; default: one common variance, estimated{p_end}
{synopt :{opt blockv:ar}}Gaussian model with a variance for every pair of blocks{p_end}
{synopt :{opt icl(type)}}{cmd:blockmodels} (default) or {cmd:exact}, the exact ICL with conjugate priors of R {cmd:greed}{p_end}
{synopt :{opt greedy}}with {cmd:icl(exact)}: improve the partitions by node swaps and merges on the exact ICL{p_end}
{synopt :{opt order:blocks}}number the blocks by decreasing size{p_end}
{synopt :{opt cov:ariates(netlist)}}dyadic covariates: networks of the nwcommands session with the same actors (for a two-mode network, the same two modes); the coefficients are estimated with the
block parameters{p_end}
{synopt :{opt absd:iff(varlist)}}covariates {it:|x_i - x_j|} from numeric node variables (one covariate per variable){p_end}
{synopt :{opt sam:e(varlist)}}covariates {it:1(x_i = x_j)} from node variables (numeric or string){p_end}
{synopt :{opt sign:eddiff(varlist)}}covariates {it:x_i - x_j} from numeric node variables; directed networks only{p_end}
{synopt :{opt node:covariates(varlist)}}numeric node variables that shape the prior probability of the blocks (multinomial logit); one-mode and two-mode networks{p_end}
{synopt :{opt nodecovariates2(varlist)}}the same for the second mode of a two-mode network (nodecovariates() then refers to the first mode){p_end}
{synopt :{opt nocons:tant}}with {opt nodecovariates()}: no constant in the membership regression{p_end}
{synopt :{opt gr:oups(labels)}}multipartite model: the group of actors of each network (see Multipartite networks){p_end}
{synopt :{opt seed(#)}}random-number seed of the starts; default random{p_end}
{synopt :{opt rest:arts(#)}}extra random starts per number of blocks, in addition to the spectral, split and merge starts; default {cmd:2} for the one-mode Bernoulli model without covariates, degree
correction and {cmd:icl(exact)} with up to 500 actors; otherwise {cmd:10} for networks with up to 500 actors, {cmd:4} up to 1500, {cmd:2} above (and at most {cmd:4} for the Bernoulli model with
covariates){p_end}
{synopt :{opt thr:eads(#)}}number of threads; default {cmd:0}, one per core. The result does not depend on it{p_end}
{synopt :{opt fast}}at most two random starts per number of blocks and no merge pass; faster, but less reliable{p_end}
{synopt :{opt gen:erate(stub)}}save the memberships: {it:stub} holds the most probable block, {it:stub}{cmd:_p1}, {it:stub}{cmd:_p2}, ... the posterior membership probabilities
(for a two-mode network
the block and probabilities of the node's own mode){p_end}
{synopt :{opt replace}}allow {opt generate()} to overwrite existing variables{p_end}
{synopt :{opt nodis:play}}suppress the output{p_end}
{synoptline}


{title:Description}

{pstd}
{cmd:nwsbm} fits stochastic block models (Holland, Laskey and Leinhardt 1983; Nowicki and Snijders 2001): every actor belongs to one of Q blocks, and the distribution of a tie depends only on the
blocks of the two actors. For two-mode networks it fits the latent block model (Govaert and Nadif 2003), with its own blocks for the actors of each mode. The models are fitted by
variational EM with a
mean-field posterior for the memberships, as in the R packages {cmd:blockmodels} and {cmd:sbm} (Leger; Chiquet, Donnet and Barbillon), whose definitions of the objective and of the integrated
classification likelihood (ICL) it follows. All computation runs in a compiled plugin.

{pstd}
{bf:Edge models.} With {cmd:model(bernoulli)} the tie probability of a pair depends on the two blocks; with {cmd:model(poisson)} the tie value is a count with a rate that depends on the two
blocks; with {cmd:model(gaussian)} it is a normal variable whose mean depends on the two blocks and whose variance is common to all pairs (estimated, or fixed with {opt sigma2()}).
With {opt blockvar}
the Gaussian model has a variance for every pair of blocks (and so twice as many parameters); variances are bounded below by 0.001 times the variance of all ties, which keeps a block pair with very
few ties from producing an infinite likelihood. Zero ties of a valued network count as observed zeros.

{pstd}
{bf:Covariates.} With {opt covariates()}, {opt absdiff()}, {opt same()} or {opt signeddiff()} the expected tie of a pair depends on the blocks and on pair-level covariates {it:x_ij1, ..., x_ijp}: the
link function of the mean (logit for {cmd:bernoulli}, log for {cmd:poisson}, identity for {cmd:gaussian}) equals a block parameter plus the sum of the coefficients times the covariates, as in the
covariate models of {cmd:blockmodels} and {cmd:sbm}. The coefficients are common to all blocks; each adds one parameter to the ICL. Their standard errors are the square roots of the diagonal of the
inverse information matrix of the coefficients, with the block parameters profiled out, at the estimated block memberships; they are conditional on the memberships and do not reflect the uncertainty
about the blocks. (The R packages report no standard errors.) The variance matrix is {cmd:e(V_beta)}, the standard errors are {cmd:e(se_beta)}. Node variables are read from the dataset: row {it:i} is
actor {it:i} of the network (as with {opt generate()}); for a two-mode network the variable is compared between an actor of mode 1 and an actor of mode 2. Covariate networks must contain no missing
values, must be symmetric when the network is undirected and must not be constant over the pairs. The block parameters {cmd:e(pi)} are then those of a pair with all covariates equal to 0 (response
scale); the coefficients are in {cmd:e(beta)} and are displayed after the block table with standard errors, z values, p-values and 95% confidence intervals. Missing ties are left out of the covariate
models as of the models without covariates (the R covariate models for the Bernoulli and Poisson edges count them as zeros). Degree correction and {opt icl(exact)} are not available with covariates.

{pstd}
{it:Computing time and memory.} Covariates make the pair terms depend on the pair, so the plugin holds dense {it:n x n} matrices (about {it:8 (3 + p + 3T) n^2} bytes for {it:p} covariates and {it:T}
threads) instead of the sparse adjacency lists. The Poisson and Gaussian models need {it:O(n^2 Q)} operations per sweep. The Bernoulli model needs {it:O(n^2 Q^2)} (one tabulated
logistic term per pair
and pair of blocks) and is the slowest: on one thread, 100 actors with {cmd:maxblocks(5)} take about 2 seconds and 200 actors about 6 seconds on a recent laptop; use more threads, {opt fast} or a
smaller {opt maxblocks()}. A note is shown above 1000 actors; networks above about 3000 actors are refused.

{pstd}
{bf:Degree correction.} With {opt degreecorrected} the Poisson rate of a pair is the product of a degree parameter of each actor and a rate that depends on the two blocks (Karrer and Newman 2011), so
that actors with very different degrees can share a block. The degree parameters are profiled out (they are proportional to the observed degrees); a network with strongly varying degrees is otherwise
split into blocks by degree. A directed network has an out-degree and an in-degree parameter. For a two-mode network every row actor and every column actor has a degree parameter (Poisson rate of a
cell: row degree times column degree times a rate that depends on the two blocks).

{pstd}
{bf:Choosing the number of blocks.} With {opt maxblocks()} every Q in the range is fitted and the Q with the largest ICL is reported (cells whose ICL lies within 1e-9 of the largest are ties; the
first of them in the table is chosen, that is the smaller Q, for a two-mode network the smaller Q1 and then the smaller Q2; {cmd:estat icl} stars the same cell). With {opt icl(exact)} several cells
often tie exactly, because a fit with empty blocks has the partition of a fit with fewer blocks; the table shows ICL, the variational lower bound J, the expected complete-data log likelihood PL and
the number of parameters for every Q (every pair of block numbers for a two-mode network). Each Q is started from a spectral clustering of the residual of the one-block model, from splits of the best
solution with one block fewer, from merges of the best solution with one block more, and from {opt restarts()} random starts; the fit with the largest ICL is kept. The first fit of a number of blocks
therefore does not depend on how many random starts there are. The default of {opt restarts()} is 2 for the plain Bernoulli model (no covariates, no degree correction, no {opt icl(exact)}) with up to
500 actors, 10 for the other models with up to 500 actors, 4 up to 1500 actors and 2 above (at most 4 for the Bernoulli model with covariates). In a simulation of 1,056 networks of 50 to 500 actors,
directed and undirected, with 2 to 8 planted blocks and strong to very weak block structure, 2 random starts selected the same number of blocks as 10 in 99.7% of the networks and an ICL within 0.5 of
it in 99.9%, in about 55% of the time. {opt fast} is faster still but less reliable (in a replication it was worse by more than 0.5 ICL points in 5 of 192 networks); compare it with a fit without
{opt fast} when the result matters. The starts are evaluated by {opt threads()} threads; each start is deterministic given {opt seed()}, so the result is the same for any number of threads.

{pstd}
The ICL of {cmd:blockmodels} is
{it:ICL = PL - 1/2 [ P log(N) + (Q - 1) log(n) ]}
for a one-mode network and
{it:ICL = PL - 1/2 [ P log(N) + (Q1 - 1) log(n1) + (Q2 - 1) log(n2) ]}
for a two-mode network, where {it:PL} is the expected complete-data log likelihood under the fitted membership probabilities, {it:P} the number of parameters of the edge model (Q*Q for a directed
network, Q(Q+1)/2 for an undirected one, Q1*Q2 for a two-mode network, plus one for the estimated variance of the Gaussian model), {it:N} the number of observed pairs (ordered pairs when directed,
unordered pairs when undirected, cells when two-mode) and {it:n} the number of actors of the mode. The entropy of the memberships is not added. Larger is better.

{pstd}
The ICL printed by default is therefore the approximation of {cmd:blockmodels} and {cmd:sbm}: the expected complete-data log likelihood at the variational fit, penalised as for a BIC, with no entropy
term and no prior on the parameters. It can prefer a different number of blocks than the exact ICL ({opt icl(exact)}, below); for the Lazega advice network the approximation selects 4 blocks and the
exact ICL selects 6. The ICL of a given number of blocks depends slightly on the seed, because the variational fit can end in a slightly different local optimum (for 6 blocks on
that network the value
differs in the second decimal between seeds); fix {opt seed()} to reproduce a table.

{pstd}
{opt icl(exact)} replaces it by the exact ICL with conjugate priors (Dirichlet(1) for the block proportions, Beta(1,1) for the tie probabilities of the Bernoulli model, the priors
of R {cmd:greed} for
the degree-corrected Poisson model), evaluated at the most probable partition of every fitted Q, and selects Q by it. It is available for {cmd:model(bernoulli)} (one-mode networks), for
{cmd:model(poisson)} (one-mode networks; with {opt degreecorrected} also two-mode networks) and for {cmd:model(gaussian)} with one common estimated variance (one-mode networks), without missing
ties. No R package has the plain Poisson and the Gaussian model, so their priors are fixed here: a gamma prior with shape 1 and rate 1/{it:p} on every block-pair rate ({it:p} is the mean tie value),
and for the Gaussian model block means N({it:m}, {it:s}2) with {it:m} the overall mean and the variance {it:s}2 inverse-gamma(2, {it:v}) with {it:v} the variance of the ties; all terms are kept, and
the value was checked against numerical integration. {opt icl(exact)} with these two models cannot be combined with {opt blockvar}, {opt sigma2()} or {opt greedy}. For the degree-corrected two-mode
model the value is that of R {cmd:greed} ({cmd:DcLbm}), which leaves the terms that do not depend on the partition out. The table then holds the exact ICL in the ICL column and the criterion of
{cmd:blockmodels} in {cmd:e(ICLbm)}.

{pstd}
With covariates, {opt icl(exact)} is available for {cmd:model(gaussian)} with one common variance on one-mode networks: given the partition the model is a linear regression on the block-cell
indicators and the covariates, and the block means (N(m0, s2)), the coefficients (N(0, s2 r_k), r_k the mean square of covariate k) and the variance (inverse-gamma(2, sample
variance of the ties)) are
integrated out in closed form. There is no counterpart in R {cmd:sbm} or {cmd:greed}; the value is verified against a multivariate-normal marginal likelihood with numerical integration over the
variance. The Bernoulli and Poisson covariate models are not available with {opt icl(exact)}: given the partition their likelihood (logistic or log-linear regression on the block indicators and
covariates) has no conjugate prior, so the integral over the block parameters and coefficients has no closed form, and a Laplace approximation would be an approximation, not the
exact criterion (it is
not offered, since its error could not be checked against an exact value); use the default ICL there. {opt greedy} (with {opt icl(exact)}) searches for better partitions on the
exact criterion, as the
hybrid search of {cmd:greed}: starting from the fitted partition of every number of blocks it moves single actors to other blocks as long as the exact ICL increases, and for every number of blocks it
also tries the best merge of two blocks of the solution with one more block and keeps the better result. The memberships are then hard (probabilities 0 or 1) and the other criteria are evaluated at
the hard partition. The exact ICL is never lower than without {opt greedy}.

{pstd}
The block labels are arbitrary; with {opt orderblocks} the blocks are numbered by decreasing size (the number of actors by most probable block; for a two-mode network each mode separately), all
results ({cmd:e(pi)}, {cmd:e(alpha)}, {cmd:e(blocksize)}, {cmd:e(sigma2_block)} and the memberships of {opt generate()}) follow that order. Without covariates the cost of an iteration grows with the
number of ties and blocks, not with the square of the number of actors, but each Q is started many times: reduce {opt restarts()}, or try {opt fast} and compare it with a fit without it, for large
networks.


{title:Multiplex networks}

{pstd}
Several one-mode networks on the same actors (all directed or all undirected) are fitted as one multiplex model by naming them all:

{phang2}{cmd:nwsbm} {it:net1 net2} [{it:net3} ...]{cmd:,} [{opt model(families)} {opt blocks(#)} {opt maxblocks(#)} {opt minblocks(#)} {opt selfloops} [{opt blockvar} | {opt commonvar} |
{opt dependent}] {opt seed(#)} {opt rest:arts(#)} {opt gen:erate(stub)} {opt replace}]

{pstd}
The layers share the blocks of the actors and are independent given the blocks; every layer has its own block parameter matrix (and, for the Gaussian family, its own variance).
{opt model()} gives one
family for all layers or one family per layer (for example {cmd:model(bernoulli poisson)}). The fit follows R {cmd:sbm} ({cmd:estimateMultiplexSBM} with independent layers):
variational EM, ICL = PL -
1/2 [sum over layers of (parameters x log of the number of observed pairs) + (Q - 1) log n], Q chosen by the largest ICL. {cmd:e(pi1)}, {cmd:e(pi2)}, ... are the block parameters of the layers,
{cmd:e(sigma2)} the variances of the layers (0 for other families), {cmd:e(layers)} the number of layers; {cmd:estat icl} and {opt generate()} work, the other {cmd:estat} commands and {cmd:nwsbmplot}
do not. As in {cmd:sbm}, the Poisson constant (sum of log y!) is not part of the multiplex log likelihood. Self-loops are ignored as in the one-layer fit; {opt selfloops} counts the diagonal as
observed zeros, as {cmd:sbm} does, which makes the ICL equal to the one of {cmd:sbm}. {opt blockvar} gives every Gaussian layer a variance for every pair of blocks, as R {cmd:sbm}
does (the default is
one variance per layer): the layer has twice as many parameters, {cmd:e(sigma2_1)}, {cmd:e(sigma2_2)}, ... hold the variances of the layers (laid out as {cmd:e(pi1)}, ...) and {cmd:e(sigma2)} the
pooled residual variance of every layer; {cmd:estat simulate} and {cmd:estat gof} use them. {opt commonvar} (all layers Gaussian) gives all layers one common variance, estimated from the pooled
residual sum of squares; its ICL is that of {cmd:blockmodels} (every parameter counted with the logarithm of the total number of observed pairs of all layers), and the memberships are clamped as in
{cmd:blockmodels}. With {opt blockvar} or {opt commonvar} the diagonal is left out of the data unless {opt selfloops} is given; in the multiplex fit variances are bounded below by
1e-8 (the fit of one
network bounds them by 0.001 times the variance of all ties, see above). {opt blockvar} and {opt commonvar} cannot be combined. {opt dependent} fits layers that are not independent
given the blocks (R
{cmd:sbm} {cmd:estimateMultiplexSBM(dependent = TRUE)}, which uses {cmd:blockmodels}): exactly two Bernoulli layers, whose four joint tie patterns 00, 01, 10 and 11 have a probability for every pair
of blocks ({cmd:e(pi00)}, {cmd:e(pi01)}, {cmd:e(pi10)}, {cmd:e(pi11)}; {cmd:e(pi1)} and {cmd:e(pi2)} are the marginal tie probabilities of the layers), or any number of Gaussian layers, with a mean
vector for every pair of blocks ({cmd:e(pi1)}, {cmd:e(pi2)}, ...) and one covariance matrix of the layers for all pairs of blocks ({cmd:e(Sigma)}); other families and a different number of Bernoulli
layers stop with an error. As in {cmd:blockmodels}, a missing tie counts as 0 and as observed ({cmd:e(n_missing)} counts them), the diagonal is not part of the data, the memberships are clamped into
[0.1/n, 1 - 0.1/n], the ICL counts every parameter (a full {it:L} x {it:L} covariance matrix for the Gaussian layers, three probabilities per pair of blocks for the Bernoulli layers) with the
logarithm of the number of observed pairs of all layers, and the covariance matrix is the one {cmd:blockmodels} uses (residual of the soft mean); eigenvalues of the covariance matrix are floored at
1e-10 times the largest one. {opt dependent} cannot be combined with {opt blockvar}, {opt commonvar} or {opt selfloops}; {cmd:estat fitted}, {cmd:simulate}, {cmd:gof} and {cmd:bootstrap} are not
available after it ({cmd:estat icl}, {cmd:estat blocks} and {opt generate()} are). Not available: {opt degreecorrected}, {opt greedy}, covariates, {opt sigma2()}, {cmd:icl(exact)}, missing ties in a
layer are treated as no tie in the starts but are skipped in the likelihood.


{title:Node covariates for the blocks}

{pstd}
{opt nodecovariates(varlist)} lets numeric node variables change the prior probability that an actor belongs to a block (R {cmd:sbm} {cmd:nodesCovariates} of {cmd:estimateSimpleSBM} and
{cmd:estimateBipartiteSBM}, which use {cmd:blockmodels} {cmd:membership_type = "SBM_node_covariates"}): the prior of actor i is a multinomial logit, softmax of x_i B with the last
block as the reference,
fitted by BFGS inside the EM, and the ICL counts (Q - 1) times the number of columns of x as parameters with the logarithm of the number of actors. For a two-mode network {opt nodecovariates()}
belongs to mode 1 and {opt nodecovariates2()} to mode 2. R takes the design matrix as given (without a constant); nwsbm adds a constant unless {opt noconstant} is given, so to match R exactly give
{opt noconstant} and a variable that is constant 1 yourself. {cmd:e(Bn)} (and {cmd:e(Bn2)}) hold the coefficients, one column per block except the last. Node covariates can be combined with dyadic
covariates; they are not available in multiplex and dynamic fits and not with {opt degreecorrected}, {opt greedy} or {cmd:icl(exact)}. {cmd:estat gof}, {cmd:estat simulate} and {cmd:estat bootstrap}
are not available after such a fit.


{title:Multipartite networks}

{pstd}
Several networks between groups of actors are fitted as one model with shared blocks per group (R {cmd:sbm} {cmd:estimateMultipartiteSBM} and, for several two-mode layers on the same two groups,
{cmd:estimateMultiplexSBM}; both use {cmd:GREMLINS}):

{phang2}{cmd:nwsbm} {it:net1 net2} [...]{cmd:,} [{opt groups(labels)} {opt model(families)} {opt blocks(numlist)} {opt maxblocks(numlist)} {opt minblocks(numlist)} {opt selfloops} {opt blockvar}
{opt seed(#)} {opt rest:arts(#)} {opt gen:erate(stub)} {opt replace}]

{pstd}
When any of the networks is two-mode the multipartite model is used. {opt groups()} has one entry per network: a label for a one-mode network (its actors form that group) and
{it:label1}{cmd:/}{it:label2}
for a two-mode network (mode 1 and mode 2). Without {opt groups()} all networks must be two-mode with the same actors in the same two modes. Actors of a group are identified by their position in the
networks that contain it, so the networks must list them in the same order. {opt model()} gives one family or one family per network (bernoulli, poisson, gaussian); {opt blockvar} gives the Gaussian
networks a variance for every pair of blocks as GREMLINS does. {opt blocks()}, {opt maxblocks()} and {opt minblocks()} take one number for all groups or one per group in the order
of first appearance in
{opt groups()}. All combinations between the minimum and the maximum are fitted (the default maximum is 6 blocks for two groups, 4 for three and 3 for more, at most the number of
actors) and the combination with
the largest ICL is selected; R searches the combinations by a forward-backward path and can stop earlier. A one-mode network counts its diagonal as observed zeros only with {opt selfloops} (R
always does), directed networks are recognised by their flag. The ICL is that of GREMLINS (conditional likelihood plus marginal likelihood of the memberships, no entropy term).
Results: {cmd:e(K)} (groups),
{cmd:e(groups)}, {cmd:e(Q1)}, {cmd:e(Q2)}, ..., {cmd:e(alpha1)}, ... (block proportions), {cmd:e(blocksize1)}, ..., {cmd:e(pi1)}, {cmd:e(pi2)}, ... (block parameters of the networks),
{cmd:e(sigma2)}, {cmd:e(ICLtable)} (every combination). {opt generate(stub)} creates {it:stub}{cmd:_}{it:group} and {it:stub}{cmd:_}{it:group}{cmd:_p}{it:q} in the first rows of
the data. {cmd:estat icl} and
{cmd:estat blocks} work; the other {cmd:estat} commands and {cmd:nwsbmplot} are not available. Options for a single network (degree correction, covariates, {opt dependent}, {opt commonvar}, ...) are
not available.


{title:Dependent layers with two-mode networks}

{pstd}
{opt dependent} also accepts several two-mode networks on the same two groups of actors (R {cmd:sbm} {cmd:estimateMultiplexSBM(dependent = TRUE)} with bipartite layers, the latent block versions of
{cmd:blockmodels}): exactly two Bernoulli layers ({cmd:e(pi00)}, {cmd:e(pi01)}, {cmd:e(pi10)}, {cmd:e(pi11)}) or any number of Gaussian layers ({cmd:e(pi1)}, ..., {cmd:e(Sigma)}). Give the numbers
of blocks of mode 1 and mode 2, {cmd:blocks(}{it:#1 #2}{cmd:)}; all pairs between {opt minblocks()} and {opt maxblocks()} are fitted (default maximum {cmd:min(4, actors)} per
mode). The ICL is that of
{cmd:blockmodels}; for Gaussian layers its quadratic mean term leaves out the pairs of actors with the same position in both modes, as {cmd:blockmodels} does for two-mode data.
{opt groups()}, {opt blockvar},
{opt commonvar} and {opt selfloops} are not available with {opt dependent}. {cmd:estat icl} and {opt generate()} work.


{title:Covariates with degree correction}

{pstd}
{cmd:degreecorrected} can be combined with {opt covariates()}, {opt absdiff()}, {opt same()} and {opt signeddiff()} for {cmd:model(poisson)}, on one-mode and two-mode networks: the expected tie is
{it:theta_i theta_j pi_ql exp(x_ij'beta)}, with actor weights {it:theta} (out- and in-weights for directed networks, mean 1) estimated together with the block rates and the coefficients. There is no
counterpart in R; the one-block model is the Poisson regression with sender and receiver effects and equals {cmd:glm} to 1e-7 (coefficient and log likelihood), and planted blocks and coefficients are
recovered. The standard errors of the coefficients are conditional on the memberships and the actor weights. For a two-mode network the row and column actors have their own weights and the one-block
model equals {cmd:glm} with row and column effects. Degree correction is defined only for the Poisson family (as in R {cmd:greed} and {cmd:sbm}), so it is not combined with covariates for the other
families.


{title:Zero-inflated counts}

{pstd}
{cmd:model(zipoisson)} fits a zero-inflated Poisson block model to a network of counts (one-mode or two-mode); {cmd:model(zigaussian)} fits the zero-inflated Gaussian one, in which
a tie that is not a
structural zero is normal with block mean and one common variance ({cmd:e(sigma2)}), with {cmd:e(pi)} holding the means: the tie between actors of blocks {it:q} and {it:l} is a structural zero with
probability {it:z}({it:q},{it:l}) and otherwise a Poisson count with rate {it:lambda}({it:q},{it:l}). {cmd:e(pi)} holds the rates {it:lambda} and {cmd:e(zeroprob)} the structural-zero probabilities
(undirected networks: symmetric matrices); the ICL counts two parameters per pair of blocks. The fit is variational EM (inner EM for every pair of blocks). There is no counterpart in R {cmd:sbm}; the
model is verified against independent maximum-likelihood fits of the one-block and of the planted-partition models, against the exact maximum of the marginal likelihood over all partitions of a
network with 8 actors (the lower bound does not exceed it and lies within 2 of it), and by recovering planted blocks; the zero-inflated Gaussian model is verified in the same way (its exact marginal
maximum over the partitions of an 8-actor network is bounded from above by the lower bound within 6), and the two-mode zero-inflated Poisson model against independent maximum-likelihood fits. Not
available with {opt degreecorrected}, {opt blockvar}, covariates and {opt icl(exact)}.


{title:Dynamic networks}

{pstd}
Waves of one binary network on the same actors, given in time order, are fitted as a dynamic block model with {opt dynamic}:

{phang2}{cmd:nwsbm} {it:wave1 wave2} [{it:wave3} ...]{cmd:, dynamic} [{opt blocks(#)} {opt maxblocks(#)} {opt minblocks(#)} {opt fixedparam} {opt seed(#)} {opt rest:arts(#)} {opt gen:erate(stub)}
{opt replace}]

{pstd}
Every actor follows a Markov chain over the blocks (transition matrix {cmd:e(trans)}, start distribution {cmd:e(alpha)}); the probability of a tie between two actors depends on their blocks at that
time ({cmd:e(pi1)}, {cmd:e(pi2)}, ... for the waves; the same matrix in all waves with {opt fixedparam}). The fit follows R {cmd:dynsbm} (variational EM of Matias and Miele; ICL as in
{cmd:select.dynsbm}), the number of blocks (default 2 to 4) is the one with the largest ICL. {opt generate(stub)} stores the most probable block of every actor in every wave as
{it:stub1}, {it:stub2},
.... The default for {opt restarts()} is 25. Missing ties count as no tie. The other {cmd:estat} commands, {cmd:nwsbmplot} and the options for the one-network fit are not available after a dynamic
fit.


{title:Postestimation}

{p 8 16 2}{cmd:estat icl}{p_end}
{p 8 16 2}{cmd:estat blocks}{p_end}
{p 8 16 2}{cmd:estat fitted}{cmd:,} {opt gen:erate(name)} [{opt replace}]{p_end}
{p 8 16 2}{cmd:estat simulate}{cmd:,} {opt gen:erate(name)} [{opt nsim(#)} {opt seed(#)} {opt map:members} {opt replace}]{p_end}
{p 8 16 2}{cmd:estat bootstrap}[{cmd:,} {opt reps(#)} {opt seed(#)} {opt map:members} {opt rest:arts(#)} {opt level(#)}]{p_end}
{p 8 16 2}{cmd:estat gof}[{cmd:,} {opt nsim(#)} {opt seed(#)} {opt map:members} {opt ppc}]{p_end}

{pstd}
{cmd:estat icl} lists the ICL, J, PL, H and number of parameters of every fitted Q (returned in {cmd:r(table)}); {cmd:estat blocks} lists size, proportion and within-block
connectivity (two-mode: mean
tie value) of the blocks (returned in {cmd:r(blocks)}, {cmd:r(blocks2)}). {help nwsbmplot} draws the blocked adjacency matrix and the block graph.


{pstd}
After a fit with covariates {cmd:estat bootstrap} simulates from the covariate model (link of the tie mean = link of the block parameter + the covariate terms), refits it with the same covariates and
also lists the bootstrap standard error of every coefficient ({cmd:r(se_beta)}) next to the conditional one of the fit. There is no counterpart in R {cmd:sbm}; the bootstrap standard errors are
verified on Bernoulli, Poisson and Gaussian fixtures (they agree with the conditional standard errors within a factor of 1.5 where the blocks are well determined). {cmd:estat gof, ppc} is a full
posterior predictive check: each replicate draws the memberships from the posterior membership probabilities, the block parameters from their posterior given that draw (flat priors: Beta(1,1) for the
Bernoulli family, Gamma(1/2, 0) for Poisson, the scaled inverse chi-square for the Gaussian variance) and then a network from the model; the table compares seven network statistics and the Pearson
discrepancy of the observed network with the replicates, with posterior predictive p-values (share of replicates at least as large as the observed value; values near 0 or 1 signal
misfit). {cmd:r(ppc)} holds the table. There is no counterpart in R {cmd:sbm}; the check is verified by simulation (right models give non-extreme p-values, a one-block fit to a clustered network is
flagged). {cmd:estat fitted} stores the expected value of every tie under the fitted model (the membership probabilities times the block parameters, as R {cmd:sbm}'s {cmd:predict()}) as a valued
network; {cmd:r(mean)} is the mean. {cmd:estat simulate} draws {opt nsim()} networks from the fitted model (blocks drawn from the estimated block proportions, or kept at the most probable blocks with
{opt mapmembers}; ties from the Bernoulli, Poisson or Gaussian family with the estimated parameters) and stores them as {it:name} (one draw) or {it:name}_1, {it:name}_2, ... {cmd:estat gof} compares
the observed network with {opt nsim()} (default 100) simulated ones in the mean tie value, the standard deviation and maximum of the out-strength (and in-strength if directed), the
transitivity of the
binary network (ties greater than 0) and, if directed, the reciprocity; it lists the observed value, the mean, standard deviation and 2.5 and 97.5 percent points of the simulated values and a
two-sided Monte Carlo p-value, and returns them in {cmd:r(gof)}. These three commands are available after one-mode fits, also with degree correction, covariates (also with degree correction) and zero
inflation (the actor weights of a degree-corrected fit are recomputed from the observed network; simulation draws ties from the structural-zero and count or Gaussian parts), and after multiplex
({cmd:estat fitted}, {cmd:estat simulate}, {cmd:estat gof}, one network or table per layer, named {it:name}1, {it:name}2, ...) and dynamic fits (one network per wave; blocks drawn from the fitted
Markov chain, or fixed at the most probable ones with {opt mapmembers}). No counterpart in R except {cmd:predict()} of the plain model; verified by comparing the mean of many simulated networks with
the fitted expectation. {cmd:estat gof, ppc} is also available after fits with degree correction, covariates and zero inflation and after multiplex fits (one table per layer, {cmd:r(ppc1)},
{cmd:r(ppc2)}, ...): memberships are drawn from the posterior and the replicate networks use the estimated parameters, which are held fixed because these models have no conjugate posterior for them
(the discrepancy uses the mean and variance of the structural-zero mixture where relevant); no counterpart in R, verified by simulation (correct model classes give non-extreme p-values, a one-block
fit to a clustered network is flagged). It is not available after dynamic fits. {cmd:estat gof} needs a network without missing ties; {cmd:estat bootstrap} is also available after a one-mode fit with
covariates (see below). {cmd:estat bootstrap} draws {opt reps()} (default 100) networks from the fitted model, fits the model with the same number of blocks to each (the memberships are estimated
afresh, so their uncertainty is part of the variation), matches the blocks to the original ones and lists the bootstrap standard error and percentile limits of every block parameter {cmd:pi} and of
the block proportions {cmd:alpha} (also in {cmd:r(se_pi)}, {cmd:r(lo_pi)}, {cmd:r(hi_pi)}, {cmd:r(se_alpha)}); it is available after one-mode fits (after a zero-inflated fit it
also lists the standard
errors of the structural-zero probabilities, {cmd:r(se_zeroprob)}). The simulation uses the point estimates (it is not a posterior predictive draw).


{title:Not in this version}

{pstd}
Covariates with {opt blockvar} and degree correction with covariates for the Bernoulli and Gaussian families are not available. Node covariates for the blocks do not work in
multiplex, multipartite and
dynamic fits. Multipartite fits do not search the numbers of blocks by a forward-backward path as R does but fit the full grid.


{title:Examples}

{phang2}{cmd:. nwclear}{p_end}
{phang2}{cmd:. set seed 1}{p_end}
{phang2}{cmd:. nwrandom 120, prob(0.1) name(g) undirected}{p_end}
{phang2}{cmd:. nwsbm g, maxblocks(6) seed(1) generate(blk)}{p_end}
{phang2}{cmd:. nwsbm g, blocks(3) seed(1) generate(b3)}{p_end}
{phang2}{cmd:. matrix list e(pi)}{p_end}
{phang2}{cmd:. nwsbm g, model(poisson) degreecorrected maxblocks(6) icl(exact) greedy}{p_end}
{phang2}{cmd:. nwsbm g, model(gaussian) blockvar maxblocks(5) orderblocks}{p_end}
{pstd}Several layers on the same actors (multiplex), made-up networks:{p_end}
{phang2}{cmd:. nwrandom 100, prob(0.1) name(l1) undirected}{p_end}
{phang2}{cmd:. nwrandom 100, prob(0.1) name(l2) undirected}{p_end}
{phang2}{cmd:. nwsbm l1 l2, maxblocks(4) seed(1)}{p_end}
{phang2}{cmd:. nwsbm l1 l2, maxblocks(4) seed(1) dependent}{p_end}
{phang2}{cmd:. matrix list e(pi11)}{p_end}
{pstd}Covariates, here a made-up network {it:distance} and made-up variables:{p_end}
{phang2}{cmd:. nwrandom 120, prob(0.3) name(distance) undirected}{p_end}
{phang2}{cmd:. generate age = 20 + floor(40*runiform())}{p_end}
{phang2}{cmd:. generate gender = runiform() < 0.5}{p_end}
{phang2}{cmd:. nwsbm g, model(poisson) maxblocks(5) covariates(distance) absdiff(age) same(gender)}{p_end}
{phang2}{cmd:. matrix list e(beta)}{p_end}
{phang2}{cmd:. estat blocks}{p_end}
{phang2}{cmd:. nwsbmplot, shade}{p_end}


{title:Stored results}

{pstd}
Scalars: {cmd:e(N)} actors, {cmd:e(Q)} selected blocks (for a two-mode network {cmd:e(Q1)} and {cmd:e(Q2)}, {cmd:e(N1)} and {cmd:e(N2)} actors of the two modes; {cmd:e(Q)} equals {cmd:e(Q1)}),
{cmd:e(ICL)}, {cmd:e(J)} (lower bound), {cmd:e(PL)}, {cmd:e(H)} (entropy of the memberships), {cmd:e(npar)}, {cmd:e(directed)}, {cmd:e(n_missing)} pairs with a missing tie,
{cmd:e(sigma2)} (Gaussian),
{cmd:e(ICLbm)} (with {cmd:icl(exact)}), {cmd:e(seed)}, {cmd:e(restarts)} (the number used), {cmd:e(ncov)} number of covariates.
Macros: {cmd:e(cmd)}, {cmd:e(model)}, {cmd:e(network)}, {cmd:e(degreecorrected)}, {cmd:e(icltype)}, {cmd:e(covariates)} (names of the covariates), {cmd:e(blockvar)}, {cmd:e(greedy)},
{cmd:e(membership)} ({cmd:SBM} directed, {cmd:SBM_sym} undirected, {cmd:LBM} two-mode, the names used by {cmd:blockmodels}). Multiplex fits: {cmd:e(layers)}, {cmd:e(layer_models)}, {cmd:e(networks)},
{cmd:e(commonvar)} and {cmd:e(dependent)} ("yes" or "no").
Matrices: {cmd:e(pi)} (block connectivity from a row block to a column block: tie probability, expected tie value or mean; Q x Q, or Q1 x Q2 for a two-mode network; for the degree-corrected model the
rate that multiplies the degree parameters), {cmd:e(alpha)} (block proportions; {cmd:e(alpha2)} for mode 2), {cmd:e(blocksize)} (actors by most probable block; {cmd:e(blocksize2)}), {cmd:e(ICLtable)}
(one row per fitted Q or pair of block numbers), {cmd:e(beta)} (1 x p coefficients of the covariates; with the names {it:netname}, {cmd:abs_}{it:var}, {cmd:same_}{it:var}, {cmd:diff_}{it:var}),
{cmd:e(se_beta)} and {cmd:e(V_beta)} (standard errors and variance matrix of the coefficients, conditional on the memberships), {cmd:e(sigma2_block)} (with {opt blockvar}: variance of every pair of
blocks, laid out as {cmd:e(pi)}; {cmd:e(sigma2)} is then the pooled residual variance). Multiplex fits: {cmd:e(pi1)}, {cmd:e(pi2)}, ... (block parameters of the layers), {cmd:e(sigma2_1)},
{cmd:e(sigma2_2)}, ... (with {opt blockvar}: variances of the Gaussian layers, laid out as the block parameters), and with {opt dependent} {cmd:e(Sigma)} (Gaussian layers) or {cmd:e(pi00)},
{cmd:e(pi01)}, {cmd:e(pi10)}, {cmd:e(pi11)} (two Bernoulli layers).

{pstd}
The membership probabilities are not stored in a Stata matrix (a matrix holds at most 800 rows in Stata BE); use {opt generate()}, also after a fit by typing {cmd:nwsbm, generate(}{it:stub}{cmd:)}.
In
a two-mode network the nwcommands convention puts the columns of the wide matrix into mode 1.


{title:References}

{phang}
Holland, P. W., K. B. Laskey and S. Leinhardt. 1983. Stochastic blockmodels: first steps. {it:Social Networks} 5: 109-137.

{phang}
Nowicki, K. and T. A. B. Snijders. 2001. Estimation and prediction for stochastic blockstructures. {it:Journal of the American Statistical Association} 96: 1077-1087.

{phang}
Govaert, G. and M. Nadif. 2003. Clustering with block mixture models. {it:Pattern Recognition} 36: 463-473.

{phang}
Karrer, B. and M. E. J. Newman. 2011. Stochastic blockmodels and community structure in networks. {it:Physical Review E} 83: 016107.

{phang}
Daudin, J.-J., F. Picard and S. Robin. 2008. A mixture model for random graphs. {it:Statistics and Computing} 18: 173-183.

{phang}
Biernacki, C., G. Celeux and G. Govaert. 2000. Assessing a mixture model for clustering with the integrated completed likelihood. {it:IEEE Transactions on Pattern Analysis and Machine Intelligence}
22: 719-725.


{marker plugin}{...}
{title:Compiled plugin and Mata library}

{pstd}
{cmd:net install} installs the compiled plugins (macOS, Linux and Windows) and the compiled Mata library of {cmd:nwsbm}.

{pstd}
{bf:Plugin.} If the plugin of your platform is missing, older than the {cmd:.ado} files or does not work on your computer, compile it there with
{cmd:nwinstall, buildplugin(nwsbm)}. It fetches the C source, compiles it with the C compiler of your computer (macOS, Linux and Windows) and installs the
plugin. Restart Stata afterwards. {help nwinstall##buildplugin:nwinstall} says which compiler is needed. The C source also comes with
{cmd:net get nwsbm, from(https://raw.githubusercontent.com/thomas-u-grund/nwsbm/main)}, which copies it into the current directory, and is in the folder
{cmd:native/} of the repository at {browse "https://github.com/thomas-u-grund/nwsbm"}.

{pstd}
{bf:Mata library.} If the Mata library of {cmd:nwsbm} (lnwsbm.mlib) does not load in your Stata, for example with r(3499) because a newer Stata built it,
build it with your own Stata: {cmd:nwinstall, buildmata(nwsbm)}. Restart Stata afterwards. The library is compiled against the core library, so if the core
library does not load either, use {cmd:nwinstall, buildmata(all)}. The build clears the data and the Mata objects in memory. See {help nwinstall##buildmata:nwinstall}.


{marker manual}{...}
{title:Manual}

{pstd}
A user manual (PDF in the {cmd:manual} folder of the package source) is archived at Zenodo, {browse "https://doi.org/10.5281/zenodo.24398296":doi:10.5281/zenodo.24398296}, all
versions. Please cite it
by that address and report the package version printed by {cmd:nwsbm version}.
{p_end}


{marker version}{...}
{marker provenance}{...}
{title:Version}

{p 8 17 2}
{cmd:nwsbm version}
{p_end}

{pstd}
{cmd:nwsbm version} displays the installed release of {cmd:nwsbm} and stores it in {cmd:r(version)} and {cmd:r(date)}. {cmd:nwversion} lists the core and all installed model packages.


{title:Author}

{pstd}
Thomas U. Grund, RWTH Aachen University{break}
{browse "https://github.com/thomas-u-grund/nwsbm"}


{* try-it-first: begin}{...}
{title:Try it first}

{pstd}
A short exercise in the browser introduces the idea before the command
(about five minutes, no Stata needed). The last step of the exercise runs the same network in Stata:{p_end}
{p 8 10 2}{browse "https://nwcommands.org/play/sbm-sort/":Sort the matrix}:
Reorder the rows and columns of the matrix until a pattern appears. What kind of groups are they?
Then read {browse "https://nwcommands.org/nwsbm/tutorial-1-first-sbm/":nwsbm Tutorial 1: Blocks in the karate club}.{p_end}

{* try-it-first: end}{...}

{title:Also see}

{pstd}
{help nwsbmplot}, {help nwset}, {help nwrandom}

{hline}
{pstd}{it:nwsbm version 1.4.1, 10 December 2026}{p_end}{* nwversion}
