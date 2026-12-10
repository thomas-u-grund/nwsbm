/*
 * Copyright (C) 2026 Thomas U. Grund
 * This file is part of nwsbm, a Stata package for stochastic block models. It follows the variational EM of the R packages
 * blockmodels and sbm and is written independently.
 * nwsbm is free software: you can redistribute it and/or modify it under the terms of the GNU General
 * Public License, version 3, as published by the Free Software Foundation. It is distributed in the hope
 * that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
 * or FITNESS FOR A PARTICULAR PURPOSE. See the file LICENSE for the full text.
 */
/*
	unw_sbm.do -- Mata glue of nwsbm (built into lib/lnwsbm.mlib). The estimation runs in the compiled plugin native/sbm_vem.c;
	Mata writes the adjacency matrix into the plugin's frame and unpacks the results. There is no Mata fallback.
*/
capture mata: mata drop SbmPlatform()
capture mata: mata drop SbmPluginFilename()
capture mata: mata drop SbmPluginPath()
capture mata: mata drop SbmNativeAvailable()
capture mata: mata drop SBM_PROTOCOL_NEEDED()
capture mata: mata drop SbmNat()
capture mata: mata drop SbmFit()
capture mata: mata drop sbm_ymat()
capture mata: mata drop SbmStore()
capture mata: mata drop sbm_reclen()
capture mata: mata drop _sbm_inv()
capture mata: mata drop SbmPlotMatrix()
capture mata: mata drop SbmActLab()
capture mata: mata drop sbm_hard()
capture mata: mata drop sbm_setidx()
capture mata: mata drop sbm_checkvalues()
capture mata: mata drop sbm_pushcov()
capture mata: mata drop sbm_pushvar()
capture mata: mata drop sbm_nodecov()
capture mata: mata drop sbm_mp_reset()
capture mata: mata drop sbm_mp_push()
capture mata: mata drop SbmMPFit()
capture mata: mata drop sbm_tg()
capture mata: mata drop sbm_mpstore()
capture mata: mata drop sbm_checkmodes()
capture mata: mata drop SbmFitted()
capture mata: mata drop SbmSimulate()
capture mata: mata drop SbmStats()
capture mata: mata drop SbmBoot()
capture mata: mata drop SbmMultiFit()
capture mata: mata drop SbmMultiDepFit()
capture mata: mata drop SbmDep2Fit()
capture mata: mata drop sbm_matchperm()
capture mata: mata drop SbmDynFit()
capture mata: mata drop SbmPPC()
capture mata: mata drop SbmSimulateCov()
capture mata: mata drop SbmCtx()
capture mata: mata drop SbmEntry()
capture mata: mata drop SbmFitted2()
capture mata: mata drop SbmSimulate2()
capture mata: mata drop SbmDrawZ()
capture mata: mata drop SbmMultiSim()
capture mata: mata drop SbmDynZ()
capture mata: mata drop SbmDynSim()
capture mata: mata drop SbmPostZ()
capture mata: mata drop SbmPPC2()
capture mata: mata drop SbmPPCl()
capture mata: mata drop SbmFitted_dyn()

mata:
mata set matastrict off

string scalar SbmPlatform()
{
	string scalar os

	os = st_global("c(os)")
	if (os == "Windows") return("windows")
	if (os == "MacOSX") return("macos")
	if (substr(st_global("c(machine_type)"), 1, 3) == "Mac") return("macos")
	return("unix")
}

string scalar SbmPluginFilename() return("sbm_vem_" + SbmPlatform() + ".plugin")

string scalar SbmPluginPath()
{
	string scalar fname, found, full, dir, fn

	fname = SbmPluginFilename()
	found = findfile(fname)
	if (found != "") return(found)
	full = findfile("nwsbm.ado")
	if (full == "") return("")
	pathsplit(full, dir, fn)
	return(pathjoin(pathjoin(dir, "lib"), pathjoin("plugins", pathjoin(SbmPlatform(), fname))))
}

real scalar SbmNativeAvailable()
{
	string scalar p

	p = SbmPluginPath()
	if (p == "") return(0)
	return(fileexists(p))
}

real scalar SBM_PROTOCOL_NEEDED() return(7)

class SbmNat {
	real scalar isopen, L
	string scalar origframe
	void open()
	void close()
	real colvector run()
	real colvector runraw()
}

void SbmNat::open()
{
	string scalar p, fname, q
	real scalar rc, rcl, ver

	isopen = 0
	fname = SbmPluginFilename()
	p = SbmPluginPath()
	if (p == "" | !fileexists(p)) {
		errprintf("{p 0 0 2}nwsbm: the compiled plugin {bf:%s} was not found. nwsbm fits every model with this plugin and has no Mata fallback; reinstall the package with {bf:net install nwsbm, replace}. To build the plugin on this computer run {bf:nwinstall, buildplugin(nwsbm)} (it needs a C compiler: gcc and make on Linux). This needs nwcommands 3.53.1 or later: update the core first with {bf:net install nwcommands, from(https://nwcommands.org/net/) replace}. Restart Stata afterwards. See https://nwcommands.org/nwsbm/install/#if-the-plugin-does-not-work-on-your-computer{p_end}\n", fname)
		exit(601)
	}
	origframe = st_framecurrent()
	stata("capture frame drop __nwsbm_native")
	stata("frame create __nwsbm_native")
	st_framecurrent("__nwsbm_native")
	isopen = 1
	st_addobs(4)
	(void) st_addvar("double", "v1")
	(void) st_addvar("double", "v2")
	q = char(34)
	stata("capture program drop sbmnative")
	rcl = _stata("program sbmnative, plugin using(" + q + p + q + ")", 1)
	if (rcl == 110) rcl = 0	// already defined: the plugin stays loaded in this session
	rc = rcl
	if (rcl == 0) rc = _stata("plugin call sbmnative v1 v2, " + q + "99 0" + q, 1)
	ver = .
	if (rc == 0) ver = st_data(1, 2)
	if (rc != 0 | ver != SBM_PROTOCOL_NEEDED()) {
		close()
		if (rcl != 0) {
			(void) _stata("program sbmnative, plugin using(" + q + p + q + ")")
			errprintf("{p 0 0 2}nwsbm: the compiled plugin {bf:%s} could not be loaded by Stata (r(%g); Stata's message is shown above). It was probably built for a different system or needs a newer system library. To build the plugin on this computer run {bf:nwinstall, buildplugin(nwsbm)} (it needs a C compiler: gcc and make on Linux). This needs nwcommands 3.53.1 or later: update the core first with {bf:net install nwcommands, from(https://nwcommands.org/net/) replace}. Restart Stata afterwards. See https://nwcommands.org/nwsbm/install/#if-the-plugin-does-not-work-on-your-computer{p_end}\n", fname, rcl)
		}
		else errprintf("{p 0 0 2}nwsbm: the installed plugin {bf:%s} does not match this version of nwsbm. Reinstall the package with {bf:net install nwsbm, replace}. To build the plugin on this computer run {bf:nwinstall, buildplugin(nwsbm)} (it needs a C compiler: gcc and make on Linux). This needs nwcommands 3.53.1 or later: update the core first with {bf:net install nwcommands, from(https://nwcommands.org/net/) replace}. Restart Stata afterwards. See https://nwcommands.org/nwsbm/install/#if-the-plugin-does-not-work-on-your-computer{p_end}\n", fname)
		exit(3495)
	}
}

void SbmNat::close()
{
	if (isopen) {
		st_framecurrent(origframe)
		stata("capture frame drop __nwsbm_native")
		isopen = 0
	}
}

// y: n x n (one-mode) or n1 x n2 (two-mode) matrix (missing = .); returns the stacked output of the plugin
real colvector SbmNat::run(real matrix y, real scalar directed, real scalar model, real scalar kind, real scalar dc, real scalar qmin, real scalar qmax,
	real scalar q2min, real scalar q2max, real scalar seed, real scalar restarts, real scalar s2fix, real scalar threads, real scalar fast, real matrix X, real scalar tot, real matrix Xn, real matrix Xn2)
{
	real scalar n, need, p
	real colvector blob

	n = rows(y)
	p = cols(X)
	blob = (SBM_PROTOCOL_NEEDED() \ n \ directed \ model \ qmin \ qmax \ seed \ restarts \ s2fix \ threads \ kind \ cols(y) \ q2min \ q2max \ dc \ fast \ (p + 100 * cols(Xn) + 10000 * cols(Xn2))) \ vec(y')
	if (p > 0) blob = blob \ vec(X)
	if (cols(Xn) > 0) blob = blob \ vec(Xn')
	if (cols(Xn2) > 0) blob = blob \ vec(Xn2')
	L = rows(blob)
	need = max((L, tot, 4))
	if (need > st_nobs()) st_addobs(need - st_nobs())
	st_store((1::L), 1, blob)
	stata("plugin call sbmnative v1 v2, " + char(34) + "10 " + strofreal(L) + char(34))
	return(st_data((1::tot), 2))
}

// sends a ready blob with plugin code 20 (multiplex model) and returns the first tot rows of the output
real colvector SbmNat::runraw(real colvector blob, real scalar tot, real scalar code)
{
	real scalar need

	L = rows(blob)
	need = max((L, tot, 4))
	if (need > st_nobs()) st_addobs(need - st_nobs())
	st_store((1::L), 1, blob)
	stata("plugin call sbmnative v1 v2, " + char(34) + strofreal(code) + " " + strofreal(L) + char(34))
	return(st_data((1::tot), 2))
}

// adjacency matrix of a one-mode network with the diagonal removed; an undirected network is symmetrised by the upper triangle
real matrix sbm_ymat(real matrix A, real scalar directed)
{
	real matrix y

	y = A
	_diag(y, 0)
	if (!directed) y = uppertriangle(y, 0) + uppertriangle(y, 0)'
	return(y)
}

// positions of the mode-1 and mode-2 nodes of a two-mode network (globals __nwsbm_i1, __nwsbm_i2)
void sbm_setidx(string rowvector md)
{
	external real colvector __nwsbm_i1, __nwsbm_i2
	__nwsbm_i1 = select(1..cols(md), md :== "1")'
	__nwsbm_i2 = select(1..cols(md), md :== "2")'
}

// 0 = fine, 1 = Poisson needs non-negative integers, 2 = Bernoulli needs 0/1
real scalar sbm_checkvalues(real matrix y, real scalar model)
{
	real matrix o
	o = select(vec(y), vec(y) :< .)
	if (rows(o) == 0) return(0)
	if (model == 1 | model == 3) return((min(o) < 0 | any(o :!= floor(o))) ? 1 : 0)
	if (model == 0) return(any((o :!= 0) :& (o :!= 1)) ? 2 : 0)
	return(0)
}

// appends a dyadic covariate (matrix A, observed cells only needed: one-mode n x n with the diagonal ignored, two-mode n1 x n2) as a column of the
// global __nwsbm_x (row-major vectorisation). Returns 0 = ok, 1 = missing values, 2 = not symmetric although the network is undirected, 3 = constant
real scalar sbm_pushcov(real matrix A, real scalar kind, real scalar dir)
{
	external real matrix __nwsbm_x
	real matrix B
	real colvector o

	B = A
	if (!kind) _diag(B, 0)
	if (any(B :>= .)) return(1)
	if (!kind & !dir) {
		if (max(abs(B - B')) > 1e-9 * (1 + max(abs(B)))) return(2)
	}
	o = kind ? vec(B') : select(vec(B'), vec((J(rows(B), cols(B), 1) - I(rows(B)))'))
	if (max(o) - min(o) <= 1e-12 * (1 + max(abs(o)))) return(3)
	if (cols(__nwsbm_x) == 0) __nwsbm_x = vec(B')
	else __nwsbm_x = __nwsbm_x, vec(B')
	return(0)
}

// compares the mode membership of a covariate network with the one of the fitted two-mode network (globals __nwsbm_i1, __nwsbm_i2)
real scalar sbm_checkmodes(string rowvector md)
{
	external real colvector __nwsbm_i1, __nwsbm_i2
	real colvector a, b

	a = select(1..cols(md), md :== "1")'
	b = select(1..cols(md), md :== "2")'
	return(rows(a) == rows(__nwsbm_i1) & rows(b) == rows(__nwsbm_i2) ? (all(a :== __nwsbm_i1) & all(b :== __nwsbm_i2)) : 0)
}

// covariate from a node variable of the dataset (rows = nodes in the order of the network): type "abs" = |x_i - x_j|, "same" = 1(x_i == x_j), "diff" = x_i - x_j.
// Returns 0 = ok, 1 = missing value, 2 = not enough observations, 3 = constant, 4 = signed difference of an undirected network
real scalar sbm_pushvar(string scalar vname, string scalar type, real scalar kind, real scalar dir, real scalar nodes)
{
	external real colvector __nwsbm_i1, __nwsbm_i2
	real colvector x, x1, x2
	string colvector sx, s1, s2
	real matrix A
	real scalar isstr, i

	if (st_nobs() < nodes) return(2)
	isstr = st_isstrvar(vname)
	if (isstr & type != "same") return(5)
	if (type == "diff" & !dir & !kind) return(4)
	if (isstr) {
		sx = st_sdata((1::nodes), vname)
		if (any(sx :== "")) return(1)
		if (kind) {
			s1 = sx[__nwsbm_i1]
			s2 = sx[__nwsbm_i2]
		}
		else {
			s1 = sx
			s2 = sx
		}
		A = J(rows(s1), rows(s2), 0)
		for (i = 1; i <= rows(s1); i++) A[i, .] = (s2' :== s1[i]) :* 1
	}
	else {
		x = st_data((1::nodes), vname)
		if (any(x :>= .)) return(1)
		if (kind) {
			x1 = x[__nwsbm_i1]
			x2 = x[__nwsbm_i2]
		}
		else {
			x1 = x
			x2 = x
		}
		A = x1 # J(1, rows(x2), 1) - J(rows(x1), 1, 1) # x2'
		if (type == "abs") A = abs(A)
		else if (type == "same") A = (A :== 0) :* 1
	}
	return(sbm_pushcov(A, kind, dir))
}

// node covariates of the block memberships (R blockmodels nodes_covariates): builds the design matrix of the variables vn (a row of names) for the nodes
// of the mode (one-mode: all nodes; two-mode: mode 1 or 2 in the order of __nwsbm_i1 / __nwsbm_i2), with a constant column first when cons == 1, and stores it
// in __nwsbm_xn (mode 1) or __nwsbm_xn2 (mode 2). Returns 0 = ok, 1 = missing value, 2 = too few observations, 3 = string variable, 4 = constant variable,
// 5 = collinear columns, 6 = more columns than nodes
real scalar sbm_nodecov(string rowvector vn, real scalar nodes, real scalar kind, real scalar mode, real scalar cons)
{
	external real colvector __nwsbm_i1, __nwsbm_i2
	external real matrix __nwsbm_xn, __nwsbm_xn2
	real matrix X, Z
	real colvector x, idx
	real scalar j

	if (st_nobs() < nodes) return(2)
	X = J(nodes, 0, .)
	for (j = 1; j <= cols(vn); j++) {
		if (st_isstrvar(vn[j])) return(3)
		x = st_data((1::nodes), vn[j])
		if (any(x :>= .)) return(1)
		if (max(x) - min(x) <= 1e-12 * (1 + max(abs(x)))) return(4)
		X = X, x
	}
	if (kind) {
		idx = mode == 1 ? __nwsbm_i1 : __nwsbm_i2
		X = X[idx, .]
	}
	if (cons) X = J(rows(X), 1, 1), X
	if (cols(X) >= rows(X)) return(6)
	Z = cross(X, X)
	if (rank(Z) < cols(X)) return(5)
	if (mode == 1) __nwsbm_xn = X
	else __nwsbm_xn2 = X
	return(0)
}

// ---- multipartite model and multiplex of bipartite networks (plugin code 25) ----
// the data matrices of the networks are collected in the global __nwsbm_mpblob (row-major vectorisations) with their dimensions in __nwsbm_mpdim
void sbm_mp_reset()
{
	external real colvector __nwsbm_mpblob
	external real matrix __nwsbm_mpdim
	__nwsbm_mpblob = J(0, 1, .)
	__nwsbm_mpdim = J(0, 2, .)
}

void sbm_mp_push(real matrix y)
{
	external real colvector __nwsbm_mpblob
	external real matrix __nwsbm_mpdim
	__nwsbm_mpblob = __nwsbm_mpblob \ vec(y')
	__nwsbm_mpdim = __nwsbm_mpdim \ (rows(y), cols(y))
}

// stores the hard membership (variable v) and the probabilities (v_p1 ...) of group k in the first rows of the data
void sbm_mpstore(string scalar v, real scalar k)
{
	real matrix tau
	real colvector h
	real scalar i, q, n
	tau = sbm_tg(k)
	n = rows(tau)
	h = J(n, 1, .)
	for (i = 1; i <= n; i++) h[i] = (select(1..cols(tau), tau[i, .] :== max(tau[i, .])))[1]
	st_store((1::n), v, h)
	for (q = 1; q <= cols(tau); q++) st_store((1::n), v + "_p" + strofreal(q), tau[., q])
}

// membership probabilities of group k of the last multipartite fit
real matrix sbm_tg(real scalar k)
{
	external real colvector __nwsbm_tgblob
	external real matrix __nwsbm_tgdim
	real scalar off, j
	off = 0
	for (j = 1; j < k; j++) off = off + __nwsbm_tgdim[j, 1] * __nwsbm_tgdim[j, 2]
	return(colshape(__nwsbm_tgblob[(off + 1)::(off + __nwsbm_tgdim[k, 1] * __nwsbm_tgdim[k, 2])], __nwsbm_tgdim[k, 2]))
}

// n, qmin, qmax: row vectors with one entry per group; net: M x 4 (group A, group B, directed, family); fits the grid of numbers of blocks, sets the table
// (Q_1 .. Q_K ICL J PL H npar) in <pre>tab, the block parameters of the networks (<pre>pi<m>, <pre>sg<m> with block variances), the variances <pre>s2 (1 x M),
// the proportions and sizes of the groups (<pre>al<k>, <pre>bs<k>) of the selected cell; returns the row of the table of the selected cell
real scalar SbmMPFit(real rowvector n, real rowvector qmin, real rowvector qmax, real matrix net, real scalar loops, real scalar bvar, real scalar seed, real scalar restarts, real scalar ord, string scalar pre)
{
	class SbmNat scalar nat
	external real colvector __nwsbm_mpblob, __nwsbm_tgblob
	external real matrix __nwsbm_mpdim, __nwsbm_tgdim
	real scalar K, M, ncell, c, k, m, i, j, tot, off, reclen, best, bestoff, a, b, qa, qb, bi
	real rowvector Q, s2, hs
	real colvector blob, out, perm, h
	real matrix tab, pm, tau, sb
	real matrix Qs, permk

	K = cols(n)
	M = rows(net)
	ncell = 1
	for (k = 1; k <= K; k++) ncell = ncell * (qmax[k] - qmin[k] + 1)
	Qs = J(ncell, K, .)
	for (c = 1; c <= ncell; c++) {
		j = c - 1
		for (k = K; k >= 1; k--) {
			Qs[c, k] = qmin[k] + mod(j, qmax[k] - qmin[k] + 1)
			j = floor(j / (qmax[k] - qmin[k] + 1))
		}
	}
	tot = 0
	for (c = 1; c <= ncell; c++) {
		reclen = 5 + K + sum(Qs[c, .])
		for (k = 1; k <= K; k++) reclen = reclen + n[k] * Qs[c, k]
		for (m = 1; m <= M; m++) reclen = reclen + Qs[c, net[m, 1]] * Qs[c, net[m, 2]] * (1 + bvar) + 1
		tot = tot + reclen
	}
	blob = (SBM_PROTOCOL_NEEDED() \ K \ M \ seed \ restarts \ (loops + 2 * bvar) \ 0) \ n' \ qmin' \ qmax'
	for (m = 1; m <= M; m++) blob = blob \ net[m, .]'
	blob = blob \ __nwsbm_mpblob
	nat.open()
	out = nat.runraw(blob, tot, 25)
	nat.close()
	tab = J(ncell, K + 5, .)
	off = 0
	best = 1
	bestoff = 0
	for (c = 1; c <= ncell; c++) {
		Q = out[(off + 6)::(off + 5 + K)]'
		reclen = 5 + K + sum(Q)
		for (k = 1; k <= K; k++) reclen = reclen + n[k] * Q[k]
		for (m = 1; m <= M; m++) reclen = reclen + Q[net[m, 1]] * Q[net[m, 2]] * (1 + bvar) + 1
		tab[c, .] = (Q, out[off + 1], out[off + 2], out[off + 3], out[off + 4], out[off + 5])
		if (c == 1 | tab[c, K + 1] > tab[best, K + 1] + 1e-9) {
			best = c
			bestoff = off
		}
		off = off + reclen
	}
	Q = tab[best, 1..K]
	off = bestoff + 5 + K
	__nwsbm_tgblob = J(0, 1, .)
	__nwsbm_tgdim = J(K, 2, .)
	permk = J(K, max(Q), .)
	for (k = 1; k <= K; k++) {
		tau = colshape(out[(off + 1)::(off + n[k] * Q[k])], Q[k])
		off = off + n[k] * Q[k]
		__nwsbm_tgdim[k, .] = (n[k], Q[k])
		hs = J(1, Q[k], 0)
		for (i = 1; i <= n[k]; i++) {
			bi = (select(1..Q[k], tau[i, .] :== max(tau[i, .])))[1]
			hs[bi] = hs[bi] + 1
		}
		perm = ord ? order((-hs', (1::Q[k])), (1, 2)) : (1::Q[k])
		permk[k, 1..Q[k]] = perm'
		tau = tau[., perm]
		hs = hs[perm]
		__nwsbm_tgblob = __nwsbm_tgblob \ vec(tau')
		st_matrix(pre + "bs" + strofreal(k), hs)
	}
	s2 = J(1, M, .)
	for (m = 1; m <= M; m++) {
		qa = Q[net[m, 1]]
		qb = Q[net[m, 2]]
		pm = colshape(out[(off + 1)::(off + qa * qb)], qb)
		off = off + qa * qb
		if (bvar) {
			sb = colshape(out[(off + 1)::(off + qa * qb)], qb)
			off = off + qa * qb
		}
		s2[m] = out[off + 1]
		off = off + 1
		// permute the blocks of the two groups (order of decreasing size)
		pm = pm[permk[net[m, 1], 1..qa]', permk[net[m, 2], 1..qb]']
		if (bvar) sb = sb[permk[net[m, 1], 1..qa]', permk[net[m, 2], 1..qb]']
		st_matrix(pre + "pi" + strofreal(m), pm)
		if (bvar) st_matrix(pre + "sg" + strofreal(m), sb)
	}
	for (k = 1; k <= K; k++) {
		h = out[(off + 1)::(off + Q[k])]
		off = off + Q[k]
		h = h[permk[k, 1..Q[k]]']
		st_matrix(pre + "al" + strofreal(k), h')
	}
	st_matrix(pre + "s2", s2)
	st_matrix(pre + "tab", tab)
	st_matrix(pre + "Q", Q)
	return(best)
}

// inverse of a symmetric positive definite information matrix (missing matrix if it is singular)
real matrix _sbm_inv(real matrix info)
{
	real matrix v

	v = cholinv(0.5 * (info + info'))
	if (any(v :>= .)) return(J(rows(info), cols(info), .))
	return(v)
}

// length of one plugin record
real scalar sbm_reclen(real scalar n1, real scalar n2, real scalar q1, real scalar q2, real scalar p, real scalar bv, | real scalar pc, real scalar pc2)
{
	real scalar l
	l = 9 + n1 * q1 + q1 * (q2 > 0 ? q2 : q1) + q1 + p + p * p
	if (args() > 6) l = l + pc * q1 + (q2 > 0 ? pc2 * q2 : 0)
	if (q2 > 0) l = l + n2 * q2 + q2
	if (bv) l = l + q1 * (q2 > 0 ? q2 : q1)
	return(l)
}

// Fits Qmin..Qmax (one-mode) or the grid (Q1min..Q1max) x (Q2min..Q2max) (two-mode); sets Stata matrices
//   tabname (one row per fit: Q [Q2] ICL J PL H npar) and, for the selected fit, pi, alpha, blocksize (and alpha2 / blocksize2 for the columns of a
//   two-mode network); the membership probabilities stay in __nwsbm_tau (and __nwsbm_tau2); scalars __nwsbm_Q, __nwsbm_Q2, __nwsbm_sigma2
// returns the selected Q (rows block count for a two-mode network)
real scalar SbmFit(real matrix y, real scalar directed, real scalar model, real scalar kind, real scalar dc, real scalar qmin, real scalar qmax,
	real scalar q2min, real scalar q2max, real scalar seed, real scalar restarts, real scalar s2fix, real scalar threads, real scalar fast, real scalar exact, real scalar ord, real scalar bvar, real matrix X,
	string scalar tabname, string scalar piname, string scalar alphaname, string scalar sizename, string scalar alpha2name, string scalar size2name, string scalar betaname)
{
	class SbmNat scalar nat
	real colvector out
	real scalar n1, n2, k, l, off, nfit, best, i, qq, qq2, tot, bestoff, np
	real matrix tab, pm, info, vm, s2m
	real rowvector hs, hs2, mx, alv, al2v, bv
	real colvector perm
	external real matrix __nwsbm_tau, __nwsbm_tau2, __nwsbm_xn, __nwsbm_xn2
	real matrix Bn, Gn
	real scalar pc, pc2

	n1 = rows(y)
	n2 = cols(y)
	np = cols(X)
	pc = cols(__nwsbm_xn)
	pc2 = kind ? cols(__nwsbm_xn2) : 0
	if (pc == 0) __nwsbm_xn = J(0, 0, .)
	if (pc2 == 0) __nwsbm_xn2 = J(0, 0, .)
	if (model >= 3) bvar = 1
	if (!kind) {
		q2min = 0
		q2max = 0
	}
	tot = 0
	if (kind) {
		for (k = qmin; k <= qmax; k++) for (l = q2min; l <= q2max; l++) tot = tot + sbm_reclen(n1, n2, k, l, np, bvar, pc, pc2)
	}
	else {
		for (k = qmin; k <= qmax; k++) tot = tot + sbm_reclen(n1, n1, k, 0, np, bvar, pc, 0)
	}
	nat.open()
	out = nat.run(y, directed, model, kind, dc + 2 * bvar, qmin, qmax, q2min, q2max, seed, restarts, s2fix, threads, fast, X, tot, pc > 0 ? __nwsbm_xn : J(n1, 0, .), pc2 > 0 ? __nwsbm_xn2 : J(n2, 0, .))
	nat.close()
	nfit = kind ? (qmax - qmin + 1) * (q2max - q2min + 1) : (qmax - qmin + 1)
	tab = J(nfit, kind ? (exact ? 8 : 7) : (exact ? 7 : 6), .)
	off = 0
	best = 1
	bestoff = 0
	for (i = 1; i <= nfit; i++) {
		k = out[off + 7]
		l = out[off + 8]
		if (exact & out[off + 9] < -1e299) {
			errprintf("icl(exact) is available for the Bernoulli, Poisson and Gaussian models of one-mode networks without covariates (Poisson and Gaussian without missing ties), for the Gaussian model with covariates, for the degree-corrected Poisson model of one-mode and two-mode networks, all without missing ties\n")
			exit(198)
		}
		if (kind & exact) tab[i, .] = (k, l, out[off + 9], out[off + 2], out[off + 3], out[off + 4], out[off + 5], out[off + 1])
		else if (kind) tab[i, .] = (k, l, out[off + 1], out[off + 2], out[off + 3], out[off + 4], out[off + 5])
		else if (exact) tab[i, .] = (k, out[off + 9], out[off + 2], out[off + 3], out[off + 4], out[off + 5], out[off + 1])
		else tab[i, .] = (k, out[off + 1], out[off + 2], out[off + 3], out[off + 4], out[off + 5])
		if (i == 1 | tab[i, kind ? 3 : 2] > tab[best, kind ? 3 : 2] + 1e-9) {
			best = i
			bestoff = off
		}
		off = off + sbm_reclen(n1, n2, k, l, np, bvar, pc, pc2)
	}
	qq = out[bestoff + 7]
	qq2 = out[bestoff + 8]
	st_numscalar("__nwsbm_Q", qq)
	st_numscalar("__nwsbm_Q2", qq2)
	st_numscalar("__nwsbm_sigma2", out[bestoff + 6])
	off = bestoff + 9
	__nwsbm_tau = colshape(out[(off + 1)::(off + n1 * qq)], qq)
	off = off + n1 * qq
	if (kind) {
		__nwsbm_tau2 = colshape(out[(off + 1)::(off + n2 * qq2)], qq2)
		off = off + n2 * qq2
		pm = colshape(out[(off + 1)::(off + qq * qq2)], qq2)
		off = off + qq * qq2
	}
	else {
		__nwsbm_tau2 = J(0, 0, .)
		pm = colshape(out[(off + 1)::(off + qq * qq)], qq)
		off = off + qq * qq
	}
	st_matrix(tabname, tab)
	alv = out[(off + 1)::(off + qq)]'
	off = off + qq
	if (kind) {
		al2v = out[(off + 1)::(off + qq2)]'
		off = off + qq2
	}
	if (np > 0) {
		bv = out[(off + 1)::(off + np)]'
		off = off + np
		info = colshape(out[(off + 1)::(off + np * np)], np)
		off = off + np * np
		vm = _sbm_inv(info)
		if (vm[1, 1] >= .) st_matrix("__nwsbm_V", J(np, np, .))
		else st_matrix("__nwsbm_V", vm)
		st_matrix(betaname, bv)
	}
	if (bvar) {
		if (kind) s2m = colshape(out[(off + 1)::(off + qq * qq2)], qq2)
		else s2m = colshape(out[(off + 1)::(off + qq * qq)], qq)
		off = off + qq * (kind ? qq2 : qq)
	}
	if (pc > 0) {
		Bn = colshape(out[(off + 1)::(off + pc * qq)], qq)
		off = off + pc * qq
	}
	if (pc2 > 0) Gn = colshape(out[(off + 1)::(off + pc2 * qq2)], qq2)
	hs = J(1, qq, 0)
	for (k = 1; k <= n1; k++) {
		mx = __nwsbm_tau[k, .]
		i = (select(1..qq, mx :== max(mx)))[1]
		hs[i] = hs[i] + 1
	}
	if (kind) {
		hs2 = J(1, qq2, 0)
		for (k = 1; k <= n2; k++) {
			mx = __nwsbm_tau2[k, .]
			i = (select(1..qq2, mx :== max(mx)))[1]
			hs2[i] = hs2[i] + 1
		}
	}
	if (ord) {
		// blocks in decreasing order of their (hard) size; ties keep the original order
		perm = order((-hs', (1::qq)), (1, 2))
		__nwsbm_tau = __nwsbm_tau[., perm]
		alv = alv[perm]
		hs = hs[perm]
		if (pc > 0) {
			Bn = Bn[., perm]
			Bn = Bn :- Bn[., qq]
		}
		pm = kind ? pm[perm, .] : pm[perm, perm]
		if (bvar) s2m = kind ? s2m[perm, .] : s2m[perm, perm]
		if (kind) {
			perm = order((-hs2', (1::qq2)), (1, 2))
			__nwsbm_tau2 = __nwsbm_tau2[., perm]
			al2v = al2v[perm]
			hs2 = hs2[perm]
			if (pc2 > 0) {
				Gn = Gn[., perm]
				Gn = Gn :- Gn[., qq2]
			}
			pm = pm[., perm]
			if (bvar) s2m = s2m[., perm]
		}
	}
	st_matrix(piname, pm)
	if (pc > 0) st_matrix("__nwsbm_Bn", Bn)
	if (pc2 > 0) st_matrix("__nwsbm_Gn", Gn)
	if (bvar) st_matrix("__nwsbm_S2", s2m)
	st_matrix(alphaname, alv)
	st_matrix(sizename, hs)
	if (kind) {
		st_matrix(alpha2name, al2v)
		st_matrix(size2name, hs2)
	}
	return(qq)
}

// stores the hard memberships (and optionally the probabilities) of the last fit in variables. One-mode: rows 1..n. Two-mode: idx1 and idx2 give
// the rows (positions of the network's nodes) of the mode-1 and mode-2 nodes; the probabilities are those of the node's own mode.
void SbmStore(string scalar stub, real scalar probs, | real colvector idx1, real colvector idx2)
{
	external real matrix __nwsbm_tau, __nwsbm_tau2
	real scalar n, q, k
	real colvector hard
	real rowvector mx

	n = rows(__nwsbm_tau)
	q = cols(__nwsbm_tau)
	hard = J(n, 1, 1)
	for (k = 1; k <= n; k++) {
		mx = __nwsbm_tau[k, .]
		hard[k] = (select(1..q, mx :== max(mx)))[1]
	}
	if (args() < 3) {
		st_store((1::n), stub, hard)
		if (probs) for (k = 1; k <= q; k++) st_store((1::n), stub + "_p" + strofreal(k), __nwsbm_tau[., k])
		return
	}
	st_store(idx1, stub, hard)
	if (probs) for (k = 1; k <= q; k++) st_store(idx1, stub + "_p" + strofreal(k), __nwsbm_tau[., k])
	n = rows(__nwsbm_tau2)
	q = cols(__nwsbm_tau2)
	hard = J(n, 1, 1)
	for (k = 1; k <= n; k++) {
		mx = __nwsbm_tau2[k, .]
		hard[k] = (select(1..q, mx :== max(mx)))[1]
	}
	st_store(idx2, stub, hard)
	if (probs) for (k = 1; k <= q; k++) st_store(idx2, stub + "_p" + strofreal(k), __nwsbm_tau2[., k])
}

// hard (MAP) block of every row of a tau matrix
real colvector sbm_hard(real matrix tau)
{
	real colvector h
	real scalar k
	real rowvector mx

	h = J(rows(tau), 1, 1)
	for (k = 1; k <= rows(tau); k++) {
		mx = tau[k, .]
		h[k] = (select(1..cols(tau), mx :== max(mx)))[1]
	}
	return(h)
}

// order of the actors for the plots: by most probable block; within a block by the original order, or (srt) by decreasing certainty (largest membership probability)
real colvector sbm_perm(real matrix tau, real scalar srt)
{
	real colvector h
	h = sbm_hard(tau)
	if (srt) return(order((h, -rowmax(tau), (1::rows(tau))), (1, 2, 3)))
	return(order((h, (1::rows(h))), (1, 2)))
}

// axis specifications of a blocked matrix plot (block boundaries and block numbers), written to the locals of the calling program
void sbm_axes(real colvector c1, real colvector sz1, real colvector c2, real colvector sz2, real scalar nr)
{
	real colvector ctr1, ctr2
	real scalar k
	string scalar sx, sy, lx, ly
	ctr1 = c1 - sz1 :/ 2 :+ 0.5
	ctr2 = c2 - sz2 :/ 2 :+ 0.5
	sx = ""
	sy = ""
	lx = ""
	ly = ""
	for (k = 1; k < rows(c2); k++) sx = sx + " " + strofreal(c2[k] + 0.5)
	for (k = 1; k < rows(c1); k++) sy = sy + " " + strofreal(nr - c1[k] + 0.5)
	for (k = 1; k <= rows(c2); k++) lx = lx + " " + strofreal(ctr2[k]) + " " + char(34) + strofreal(k) + char(34)
	for (k = 1; k <= rows(c1); k++) ly = ly + " " + strofreal(nr - ctr1[k] + 1) + " " + char(34) + strofreal(k) + char(34)
	st_local("__xl", sx)
	st_local("__yl", sy)
	st_local("__xlab", lx)
	st_local("__ylab", ly)
}

// data of the blocked adjacency matrix plot: writes the variables of the current dataset (ties: __x __y __v; shaded block rectangles: __yl __yh __xc __w
// __sh) and the axis specifications in locals. A: the matrix (one-mode: n x n, two-mode: rows i1, columns i2 of the full matrix); pi: connectivity
void SbmPlotMatrix(real matrix A, real scalar kind, real colvector i1, real colvector i2, real matrix pim, real scalar shade, real scalar showmiss, real scalar srt)
{
	external real matrix __nwsbm_tau, __nwsbm_tau2
	real colvector h1, h2, p1, p2, c1, c2, sz1, sz2, ctr1, ctr2
	real matrix M, T
	real scalar nr, nc, q1, q2, k, l, nt, mxp, lev, r, cc
	real colvector i, j, idx, vv
	real matrix Msk
	string scalar sx, sy, lx, ly

	h1 = sbm_hard(__nwsbm_tau)
	q1 = cols(__nwsbm_tau)
	if (kind) {
		h2 = sbm_hard(__nwsbm_tau2)
		q2 = cols(__nwsbm_tau2)
		M = A
	}
	else {
		h2 = h1
		q2 = q1
		M = A
	}
	p1 = sbm_perm(__nwsbm_tau, srt)
	if (kind) p2 = sbm_perm(__nwsbm_tau2, srt)
	else p2 = p1
	h1 = h1[p1]
	h2 = h2[p2]
	M = M[p1, p2]
	nr = rows(M)
	nc = cols(M)
	sz1 = J(q1, 1, 0)
	sz2 = J(q2, 1, 0)
	for (k = 1; k <= q1; k++) sz1[k] = sum(h1 :== k)
	for (k = 1; k <= q2; k++) sz2[k] = sz2[k] + sum(h2 :== k)
	c1 = runningsum(sz1)
	c2 = runningsum(sz2)
	ctr1 = c1 - sz1 :/ 2 :+ 0.5
	ctr2 = c2 - sz2 :/ 2 :+ 0.5
	// ties: observed nonzero cells (missing cells with showmiss as value .)
	Msk = (M :!= 0)
	if (!showmiss) Msk = Msk :& (M :< .)
	if (!kind) _diag(Msk, 0)
	idx = selectindex(vec(Msk))
	vv = vec(M)[idx]
	j = ceil(idx :/ nr)
	i = idx - (j :- 1) :* nr
	T = (j, nr :- i :+ 1, vv)
	nt = rows(T)
	// rectangles of the block pairs, shaded by the relative connectivity
	r = 0
	mxp = max(abs(pim))
	if (mxp <= 0) mxp = 1
	if (shade) r = q1 * q2
	st_addobs(nt + r)
	(void) st_addvar("double", ("__x", "__y", "__v", "__yl", "__yh", "__xc", "__w", "__sh", "__rt"))
	if (nt > 0) st_store((1::nt), ("__x", "__y", "__v"), T)
	st_store((1::(nt + r)), "__rt", (J(nt, 1, 0) \ J(r, 1, 1)))
	if (shade) {
		cc = nt
		for (k = 1; k <= q1; k++) {
			for (l = 1; l <= q2; l++) {
				cc++
				lev = ceil(4 * abs(pim[k, l]) / mxp)
				if (lev < 1) lev = 1
				if (lev > 4) lev = 4
				st_store(cc, ("__yl", "__yh", "__xc", "__w", "__sh"), (nr - c1[k] + 0.5, nr - (c1[k] - sz1[k]) + 0.5, c2[l] - sz2[l] / 2 + 0.5, sz2[l], lev))
			}
		}
	}
	sbm_axes(c1, sz1, c2, sz2, nr)
	st_local("__nr", strofreal(nr))
	st_local("__nc", strofreal(nc))
}
// data of the plot of the expected tie values: E = tau1 * pi * tau2' (posterior memberships), actors ordered by block (and certainty if srt); writes
// __x __y __v __lev (eight levels of E) and the axis locals; one-mode: the diagonal is left out
void SbmPlotExpected(real scalar kind, real matrix pim, real scalar srt)
{
	external real matrix __nwsbm_tau, __nwsbm_tau2
	real colvector p1, p2, h1, h2, sz1, sz2, c1, c2, idx, v
	real matrix E, Msk
	real scalar nr, nc, q1, q2, k, n, lo, hi
	real colvector i, j

	q1 = cols(__nwsbm_tau)
	p1 = sbm_perm(__nwsbm_tau, srt)
	h1 = sbm_hard(__nwsbm_tau)[p1]
	if (kind) {
		q2 = cols(__nwsbm_tau2)
		p2 = sbm_perm(__nwsbm_tau2, srt)
		h2 = sbm_hard(__nwsbm_tau2)[p2]
		E = __nwsbm_tau[p1, .] * pim * __nwsbm_tau2[p2, .]'
	}
	else {
		q2 = q1
		p2 = p1
		h2 = h1
		E = __nwsbm_tau[p1, .] * pim * __nwsbm_tau[p1, .]'
	}
	nr = rows(E)
	nc = cols(E)
	if (nr * nc > 2.5e6) {
		errprintf("too many cells (%g x %g) for the plot of the expected values\n", nr, nc)
		exit(1000)
	}
	sz1 = J(q1, 1, 0)
	sz2 = J(q2, 1, 0)
	for (k = 1; k <= q1; k++) sz1[k] = sum(h1 :== k)
	for (k = 1; k <= q2; k++) sz2[k] = sum(h2 :== k)
	c1 = runningsum(sz1)
	c2 = runningsum(sz2)
	Msk = J(nr, nc, 1)
	if (!kind) _diag(Msk, 0)
	idx = selectindex(vec(Msk))
	v = vec(E)[idx]
	j = ceil(idx :/ nr)
	i = idx - (j :- 1) :* nr
	lo = min(v)
	hi = max(v)
	n = rows(v)
	st_addobs(n)
	(void) st_addvar("double", ("__x", "__y", "__v", "__lev"))
	st_store((1::n), ("__x", "__y", "__v"), (j, nr :- i :+ 1, v))
	if (hi > lo) v = rowmax((ceil(8 :* (v :- lo) :/ (hi - lo)), J(n, 1, 1)))
	else v = J(n, 1, 1)
	st_store((1::n), "__lev", v)
	sbm_axes(c1, sz1, c2, sz2, nr)
	st_local("__nr", strofreal(nr))
	st_local("__nc", strofreal(nc))
	st_local("__vmin", strofreal(lo, "%9.3g"))
	st_local("__vmax", strofreal(hi, "%9.3g"))
}

// data of the membership plot of one mode: actors ordered by block and decreasing certainty; __x (position), __cum0 ... __cumQ (cumulative
// membership probabilities, for stacked bars), locals __n and __xl (block boundaries)
void SbmPlotMember(real scalar mode)
{
	external real matrix __nwsbm_tau, __nwsbm_tau2
	real matrix T
	real colvector p, h, c
	real scalar n, q, k
	string scalar sx
	T = (mode == 1 ? __nwsbm_tau : __nwsbm_tau2)
	p = sbm_perm(T, 1)
	h = sbm_hard(T)[p]
	T = T[p, .]
	n = rows(T)
	q = cols(T)
	T = (J(n, 1, 0), T * uppertriangle(J(q, q, 1)))
	st_addobs(n)
	(void) st_addvar("double", ("__x", "__cum" :+ strofreal(0..q)))
	st_store((1::n), "__x", (1::n))
	st_store((1::n), ("__cum" :+ strofreal(0..q)), T)
	c = runningsum(sbm_freq(h, q))
	sx = ""
	for (k = 1; k < q; k++) sx = sx + " " + strofreal(c[k] + 0.5)
	st_local("__xl", sx)
	st_local("__n", strofreal(n))
}

real colvector sbm_freq(real colvector h, real scalar q)
{
	real colvector f
	real scalar k
	f = J(q, 1, 0)
	for (k = 1; k <= q; k++) f[k] = sum(h :== k)
	return(f)
}
// labels of the actors for the axes of the matrix and expected plots (locals __xlab __ylab) and under the membership bars (__m1 __m2); the node positions
// of a two-mode network are in __nwsbm_i1, __nwsbm_i2
void SbmActLab(string scalar vn, real scalar two, real scalar srt)
{
	external real matrix __nwsbm_tau, __nwsbm_tau2
	external real colvector __nwsbm_i1, __nwsbm_i2
	string colvector L, L1, L2
	real colvector p1, p2, q1, q2
	real scalar i, nr, nc
	string scalar sx, sy, s1, s2
	L = subinstr(st_sdata(., vn), char(34), "")
	if (two) {
		L1 = L[__nwsbm_i1]
		L2 = L[__nwsbm_i2]
	}
	else {
		L1 = L
		L2 = L
	}
	p1 = sbm_perm(__nwsbm_tau, srt)
	p2 = two ? sbm_perm(__nwsbm_tau2, srt) : p1
	q1 = sbm_perm(__nwsbm_tau, 1)
	q2 = two ? sbm_perm(__nwsbm_tau2, 1) : q1
	nr = rows(p1)
	nc = rows(p2)
	sx = ""
	sy = ""
	s1 = ""
	s2 = ""
	for (i = 1; i <= nc; i++) sx = sx + " " + strofreal(i) + " " + char(34) + L2[p2[i]] + char(34)
	for (i = 1; i <= nr; i++) sy = sy + " " + strofreal(nr - i + 1) + " " + char(34) + L1[p1[i]] + char(34)
	for (i = 1; i <= rows(q1); i++) s1 = s1 + " " + strofreal(i) + " " + char(34) + L1[q1[i]] + char(34)
	for (i = 1; i <= rows(q2); i++) s2 = s2 + " " + strofreal(i) + " " + char(34) + L2[q2[i]] + char(34)
	st_local("__xlab", sx)
	st_local("__ylab", sy)
	st_local("__m1", s1)
	st_local("__m2", s2)
}

// expected value of every tie under the fitted model: tau * pi * tau' (the variational posterior of the memberships, as R sbm predict()); the
// diagonal is 0. One-mode, no covariates, no degree correction.
real matrix SbmFitted()
{
	external real matrix __nwsbm_tau
	real matrix P

	P = __nwsbm_tau * st_matrix("e(pi)") * __nwsbm_tau'
	_diag(P, 0)
	return(P)
}

// one network drawn from the fitted model (R sbm sampleSBM): memberships from alpha (usemap = 0) or the most probable blocks (usemap = 1),
// then ties from the family with the block parameters of e(pi). model 0 = Bernoulli, 1 = Poisson, 2 = Gaussian (variance e(sigma2) or by
// block pair, e(sigma2_block)). Undirected networks are symmetric, the diagonal is 0.
real matrix SbmSimulate(real scalar directed, real scalar model, real scalar usemap, real scalar bvar)
{
	external real matrix __nwsbm_tau
	real scalar n, q, i
	real colvector z, u
	real rowvector cs
	real matrix pm, mu, y, s2

	n = rows(__nwsbm_tau)
	q = cols(__nwsbm_tau)
	pm = st_matrix("e(pi)")
	z = J(n, 1, 1)
	if (usemap) {
		for (i = 1; i <= n; i++) z[i] = (select(1..q, __nwsbm_tau[i, .] :== max(__nwsbm_tau[i, .])))[1]
	}
	else {
		cs = runningsum(st_matrix("e(alpha)"))
		u = runiform(n, 1)
		for (i = 1; i <= n; i++) {
			z[i] = 1
			if (q > 1) z[i] = 1 + sum(u[i] :> cs[1..(q - 1)])
		}
	}
	mu = pm[z, z]
	if (model == 0) y = (runiform(n, n) :< mu)
	else if (model == 1) y = rpoisson(1, 1, mu)
	else {
		if (bvar) s2 = st_matrix("e(sigma2_block)")[z, z]
		else s2 = J(n, n, st_numscalar("e(sigma2)"))
		y = rnormal(1, 1, mu, sqrt(s2))
	}
	_diag(y, 0)
	if (!directed) y = uppertriangle(y, 0) + uppertriangle(y, 0)'
	return(y)
}

// summary statistics of a one-mode network y (diagonal ignored): 1 mean tie value, 2 sd of out-strength, 3 sd of in-strength, 4 maximal
// out-strength, 5 maximal in-strength, 6 transitivity of the binary network (ties y > 0): ties i->k closing a path i->j->k over all such paths,
// 7 reciprocity (share of ties that are reciprocated; directed only, else .)
real rowvector SbmStats(real matrix y, real scalar directed)
{
	real scalar n, t2, np, rc
	real matrix b, b2
	real colvector so, si

	n = rows(y)
	so = rowsum(y)
	si = colsum(y)'
	b = (y :> 0)
	_diag(b, 0)
	b2 = b * b
	_diag(b2, 0)
	np = sum(b2)
	t2 = np > 0 ? sum(b2 :* b) / np : .
	rc = .
	if (directed & sum(b) > 0) rc = sum(b :* b') / sum(b)
	return((sum(y) / (n * (n - 1)), sqrt(variance(so)[1, 1]), sqrt(variance(si)[1, 1]), max(so), max(si), t2, rc))
}


// permutation of the columns of pm (Q x Q) that best matches the block parameters p0 (all permutations for Q <= 7, else greedy by rows)
real rowvector sbm_matchperm(real matrix p0, real matrix pm)
{
	real scalar q, i, j, best, d, m
	real rowvector pr, bp, used
	real matrix P, P2

	q = rows(p0)
	if (q == 1) return(1)
	bp = 1..q
	if (q <= 7) {
		// all permutations: insert the value m into every position of the permutations of 1..m-1
		P = (1)
		for (m = 2; m <= q; m++) {
			P2 = J(0, m, .)
			for (i = 1; i <= rows(P); i++) {
				for (j = 1; j <= m; j++) {
					if (j == 1) pr = (m, P[i, .])
					else if (j == m) pr = (P[i, .], m)
					else pr = (P[i, 1..(j - 1)], m, P[i, j..(m - 1)])
					P2 = P2 \ pr
				}
			}
			P = P2
		}
		best = .
		for (i = 1; i <= rows(P); i++) {
			pr = P[i, .]
			d = sum(abs(p0 - pm[pr, pr]))
			if (d < best) {
				best = d
				bp = pr
			}
		}
		return(bp)
	}
	used = J(1, q, 0)
	for (i = 1; i <= q; i++) {
		best = .
		for (j = 1; j <= q; j++) {
			if (used[j]) continue
			d = sum(abs(p0[i, .] - pm[j, .]))
			if (d < best) {
				best = d
				bp[i] = j
			}
		}
		used[bp[i]] = 1
	}
	return(bp)
}

// parametric bootstrap of the block parameters: reps networks are drawn from the fitted model (SbmSimulate), the model with the same number of blocks
// is fitted to each (memberships estimated afresh, so the uncertainty of the memberships is part of the variation), and the blocks are matched to the
// original ones. Returns reps rows: vec of pi (row-major, Q*Q), then alpha (Q). The memberships of the original fit are restored at the end.
real matrix SbmBoot(real scalar reps, real scalar directed, real scalar model, real scalar bvar, real scalar usemap, real scalar seed, real scalar restarts, real matrix X, real scalar cx, real scalar dc)
{
	external real matrix __nwsbm_tau, __nwsbm_tau2
	real matrix tau0, p0, pm, y, out, tau20, zb
	real rowvector al, pe
	real scalar b, q

	tau0 = __nwsbm_tau
	tau20 = __nwsbm_tau2
	q = cols(tau0)
	p0 = st_matrix("e(pi)")
	out = J(reps, q * q + q + cols(X) + (model >= 3 ? q * q : 0), .)
	for (b = 1; b <= reps; b++) {
		__nwsbm_tau = tau0
		if (cx) y = SbmSimulate2(usemap)
		else if (cols(X) > 0) y = SbmSimulateCov(directed, model, usemap, X)
		else y = SbmSimulate(directed, model, usemap, bvar)
		(void) SbmFit(y, directed, model, 0, dc, q, q, 0, 0, seed + b, restarts, 0, 1, 0, 0, 0, bvar, X, "__sbmb_tab", "__sbmb_pi", "__sbmb_al", "__sbmb_bs", "__sbmb_al2", "__sbmb_bs2", "__sbmb_beta")
		pm = st_matrix("__sbmb_pi")
		al = st_matrix("__sbmb_al")
		pe = sbm_matchperm(p0, pm)
		out[b, 1..(q * q + q)] = (vec(pm[pe, pe]')', al[pe])
		if (cols(X) > 0) out[b, (q * q + q + 1)..(q * q + q + cols(X))] = st_matrix("__sbmb_beta")
		if (model >= 3) {
			zb = st_matrix("__nwsbm_S2")
			out[b, (q * q + q + cols(X) + 1)..(q * q + q + cols(X) + q * q)] = vec(zb[pe, pe]')'
		}
	}
	__nwsbm_tau = tau0
	__nwsbm_tau2 = tau20
	return(out)
}

// Multiplex model: ys is a rowvector of L (n x n) matrices given as the horizontal join (n x nL); models: 0/1/2 per layer. Sets __nwsbm_tau and the Stata
// matrices <tab> (Q ICL J PL H npar), <pre>1 ... <pre>L (block parameters of the layers), <pre>s2 (1 x L variances), <alpha>, <size> of the selected Q.
real scalar SbmMultiFit(real matrix ycat, real scalar directed, real scalar loops, real scalar bvar, real scalar cvar, real rowvector models, real scalar qmin, real scalar qmax, real scalar seed, real scalar restarts,
	string scalar tabname, string scalar pre, string scalar alphaname, string scalar sizename)
{
	class SbmNat scalar nat
	external real matrix __nwsbm_tau, __nwsbm_tau2
	real scalar n, L, l, q, tot, off, best, i, k, qq, mx
	real colvector blob, out
	real matrix tab, tau, pm
	real rowvector s2v, hs, alv

	n = rows(ycat)
	L = cols(ycat) / n
	blob = (SBM_PROTOCOL_NEEDED() \ n \ directed \ L \ qmin \ qmax \ seed \ restarts \ (loops + 2 * bvar + 4 * cvar) \ models')
	for (l = 1; l <= L; l++) blob = blob \ vec(ycat[., ((l - 1) * n + 1)..(l * n)]')
	tot = 0
	for (q = qmin; q <= qmax; q++) tot = tot + 6 + n * q + L * (q * q + (bvar ? q * q : 0) + 1) + q
	nat.open()
	out = nat.runraw(blob, tot, 20)
	nat.close()
	tab = J(qmax - qmin + 1, 6, .)
	off = 0
	best = .
	mx = -1e300
	for (q = qmin; q <= qmax; q++) {
		k = q - qmin + 1
		tab[k, .] = (q, out[off + 1], out[off + 2], out[off + 3], out[off + 4], out[off + 5])
		if (out[off + 1] > mx + 1e-9 * abs(mx)) {
			mx = out[off + 1]
			best = k
		}
		off = off + 6
		if (k == best) tau = colshape(out[(off + 1)::(off + n * q)], q)
		off = off + n * q
		if (k == best) {
			pm = J(0, q, .)
			s2v = J(1, L, .)
			for (l = 1; l <= L; l++) {
				st_matrix(pre + strofreal(l), colshape(out[(off + 1)::(off + q * q)], q))
				if (bvar) {
					st_matrix(pre + "sb" + strofreal(l), colshape(out[(off + q * q + 1)::(off + 2 * q * q)], q))
					off = off + q * q
				}
				s2v[l] = out[off + q * q + 1]
				off = off + q * q + 1
			}
			alv = out[(off + 1)::(off + q)]'
			off = off + q
		}
		else off = off + L * (q * q + (bvar ? q * q : 0) + 1) + q
	}
	qq = tab[best, 1]
	__nwsbm_tau = tau
	__nwsbm_tau2 = J(0, 0, .)
	hs = J(1, qq, 0)
	for (i = 1; i <= n; i++) hs[(select(1..qq, tau[i, .] :== max(tau[i, .])))[1]] = hs[(select(1..qq, tau[i, .] :== max(tau[i, .])))[1]] + 1
	st_matrix(tabname, tab)
	st_matrix(pre + "s2", s2v)
	st_matrix(alphaname, alv)
	st_matrix(sizename, hs)
	return(qq)
}

// Dependent multiplex model (plugin code 22): kind 0 = two Bernoulli layers (joint categories 00 01 10 11), kind 1 = Gaussian layers with one covariance matrix.
// Sets __nwsbm_tau and the Stata matrices <tab> (Q ICL J PL H npar), <pre>0..<pre>3 (Bernoulli: block probabilities of the categories 00 01 10 11) or
// <pre>1..<pre>L (Gaussian: block means of the layers) and <pre>S (Gaussian covariance matrix), <alpha>, <size> of the selected Q.
real scalar SbmMultiDepFit(real matrix ycat, real scalar directed, real scalar kind, real scalar qmin, real scalar qmax, real scalar seed, real scalar restarts,
	string scalar tabname, string scalar pre, string scalar alphaname, string scalar sizename)
{
	class SbmNat scalar nat
	external real matrix __nwsbm_tau, __nwsbm_tau2
	real scalar n, L, l, q, tot, off, best, i, k, qq, mx, nk
	real colvector blob, out
	real matrix tab, tau, Sg
	real rowvector hs, alv

	n = rows(ycat)
	L = cols(ycat) / n
	nk = kind == 0 ? 4 : L
	blob = (SBM_PROTOCOL_NEEDED() \ n \ directed \ L \ qmin \ qmax \ seed \ restarts \ kind)
	for (l = 1; l <= L; l++) blob = blob \ vec(ycat[., ((l - 1) * n + 1)..(l * n)]')
	tot = 0
	for (q = qmin; q <= qmax; q++) tot = tot + 6 + n * q + nk * q * q + (kind == 1 ? L * L : 0) + q
	nat.open()
	out = nat.runraw(blob, tot, 22)
	nat.close()
	tab = J(qmax - qmin + 1, 6, .)
	off = 0
	best = .
	mx = -1e300
	for (q = qmin; q <= qmax; q++) {
		k = q - qmin + 1
		tab[k, .] = (q, out[off + 1], out[off + 2], out[off + 3], out[off + 4], out[off + 5])
		if (out[off + 1] > mx + 1e-9 * abs(mx)) {
			mx = out[off + 1]
			best = k
		}
		off = off + 6
		if (k == best) tau = colshape(out[(off + 1)::(off + n * q)], q)
		off = off + n * q
		if (k == best) {
			for (l = 1; l <= nk; l++) {
				st_matrix(pre + strofreal(kind == 0 ? l - 1 : l), colshape(out[(off + 1)::(off + q * q)], q))
				off = off + q * q
			}
			if (kind == 1) {
				Sg = colshape(out[(off + 1)::(off + L * L)], L)
				st_matrix(pre + "S", Sg)
				off = off + L * L
			}
			alv = out[(off + 1)::(off + q)]'
			off = off + q
		}
		else off = off + nk * q * q + (kind == 1 ? L * L : 0) + q
	}
	qq = tab[best, 1]
	__nwsbm_tau = tau
	__nwsbm_tau2 = J(0, 0, .)
	hs = J(1, qq, 0)
	for (i = 1; i <= n; i++) hs[(select(1..qq, tau[i, .] :== max(tau[i, .])))[1]] = hs[(select(1..qq, tau[i, .] :== max(tau[i, .])))[1]] + 1
	st_matrix(tabname, tab)
	st_matrix(alphaname, alv)
	st_matrix(sizename, hs)
	return(qq)
}

// dependent multiplex of two-mode layers (plugin code 23): ycat = (Y1, Y2, ...) with n1 rows (mode 1) and n2 columns per layer
real scalar SbmDep2Fit(real matrix ycat, real scalar L, real scalar kind, real rowvector q1r, real rowvector q2r, real scalar seed, real scalar restarts,
	string scalar tabname, string scalar pre, string scalar al1name, string scalar al2name, string scalar size1name, string scalar size2name)
{
	class SbmNat scalar nat
	external real matrix __nwsbm_tau, __nwsbm_tau2
	real scalar n1, n2, l, a, b, tot, off, best, i, k, mx, nk, cells, c, Q1, Q2, ncell
	real colvector blob, out
	real matrix tab, t1, t2, Sg
	real rowvector h1, h2, alv1, alv2

	n1 = rows(ycat)
	n2 = cols(ycat) / L
	nk = kind == 0 ? 4 : L
	blob = (SBM_PROTOCOL_NEEDED() \ n1 \ n2 \ L \ q1r[1] \ q1r[2] \ q2r[1] \ q2r[2] \ seed \ restarts \ kind)
	for (l = 1; l <= L; l++) blob = blob \ vec(ycat[., ((l - 1) * n2 + 1)..(l * n2)]')
	tot = 0
	for (a = q1r[1]; a <= q1r[2]; a++) for (b = q2r[1]; b <= q2r[2]; b++) tot = tot + 7 + n1 * a + n2 * b + nk * a * b + (kind == 1 ? L * L : 0) + a + b
	nat.open()
	out = nat.runraw(blob, tot, 23)
	nat.close()
	ncell = (q1r[2] - q1r[1] + 1) * (q2r[2] - q2r[1] + 1)
	tab = J(ncell, 7, .)
	off = 0
	best = .
	mx = -1e300
	c = 0
	for (a = q1r[1]; a <= q1r[2]; a++) for (b = q2r[1]; b <= q2r[2]; b++) {
		c++
		tab[c, .] = (a, b, out[off + 1], out[off + 2], out[off + 3], out[off + 4], out[off + 5])
		if (out[off + 1] > mx + 1e-9 * abs(mx)) {
			mx = out[off + 1]
			best = c
		}
		off = off + 7
		if (c == best) t1 = colshape(out[(off + 1)::(off + n1 * a)], a)
		off = off + n1 * a
		if (c == best) t2 = colshape(out[(off + 1)::(off + n2 * b)], b)
		off = off + n2 * b
		if (c == best) {
			for (l = 1; l <= nk; l++) {
				st_matrix(pre + strofreal(kind == 0 ? l - 1 : l), colshape(out[(off + 1)::(off + a * b)], b))
				off = off + a * b
			}
			if (kind == 1) {
				st_matrix(pre + "S", colshape(out[(off + 1)::(off + L * L)], L))
				off = off + L * L
			}
			alv1 = out[(off + 1)::(off + a)]'
			off = off + a
			alv2 = out[(off + 1)::(off + b)]'
			off = off + b
		}
		else off = off + nk * a * b + (kind == 1 ? L * L : 0) + a + b
	}
	Q1 = tab[best, 1]
	Q2 = tab[best, 2]
	__nwsbm_tau = t1
	__nwsbm_tau2 = t2
	h1 = J(1, Q1, 0)
	h2 = J(1, Q2, 0)
	for (i = 1; i <= n1; i++) {
		k = (select(1..Q1, t1[i, .] :== max(t1[i, .])))[1]
		h1[k] = h1[k] + 1
	}
	for (i = 1; i <= n2; i++) {
		k = (select(1..Q2, t2[i, .] :== max(t2[i, .])))[1]
		h2[k] = h2[k] + 1
	}
	st_matrix(tabname, tab)
	st_matrix(al1name, alv1)
	st_matrix(al2name, alv2)
	st_matrix(size1name, h1)
	st_matrix(size2name, h2)
	return(best)
}

real scalar SbmDynFit(real matrix ycat, real scalar directed, real scalar T, real scalar qmin, real scalar qmax, real scalar seed, real scalar restarts, real scalar fixedp,
	string scalar tabname, string scalar transname, string scalar alphaname, string scalar betapre)
{
	class SbmNat scalar nat
	external real matrix __nwsbm_zdyn
	real scalar n, t, q, tot, off, best, k, mx, qq
	real colvector blob, out
	real matrix tab, zz, tr
	real rowvector alv

	n = rows(ycat)
	blob = (SBM_PROTOCOL_NEEDED() \ n \ directed \ T \ qmin \ qmax \ seed \ restarts \ fixedp)
	for (t = 1; t <= T; t++) blob = blob \ vec(ycat[., ((t - 1) * n + 1)..(t * n)]')
	tot = 0
	for (q = qmin; q <= qmax; q++) tot = tot + 5 + q * q + q + T * q * q + T * n
	nat.open()
	out = nat.runraw(blob, tot, 30)
	nat.close()
	tab = J(qmax - qmin + 1, 5, .)
	off = 0
	best = .
	mx = -1e300
	for (q = qmin; q <= qmax; q++) {
		k = q - qmin + 1
		tab[k, .] = (q, out[off + 1], out[off + 2], out[off + 3], out[off + 5])
		if (out[off + 1] > mx + 1e-9 * abs(mx)) {
			mx = out[off + 1]
			best = k
		}
		off = off + 5
		if (k == best) tr = colshape(out[(off + 1)::(off + q * q)], q)
		off = off + q * q
		if (k == best) alv = out[(off + 1)::(off + q)]'
		off = off + q
		if (k == best) {
			for (t = 1; t <= T; t++) st_matrix(betapre + strofreal(t), colshape(out[(off + (t - 1) * q * q + 1)::(off + t * q * q)], q))
		}
		off = off + T * q * q
		if (k == best) zz = colshape(out[(off + 1)::(off + T * n)], n)'
		off = off + T * n
	}
	qq = tab[best, 1]
	__nwsbm_zdyn = zz
	st_matrix(tabname, tab)
	st_matrix(transname, tr)
	st_matrix(alphaname, alv)
	return(qq)
}

// posterior predictive check: nrep draws of (memberships from the posterior tau, block parameters from their conjugate posterior given the draw, replicated network);
// returns nrep x 9: the 7 statistics of SbmStats of the replicate, then the realized discrepancy (sum of squared Pearson residuals) of the observed and of the replicated network
real matrix SbmPPC(real matrix y, real scalar directed, real scalar model, real scalar bvar, real scalar nrep)
{
	external real matrix __nwsbm_tau
	real scalar n, q, r, i, a, b, k, dsum, dobs, drep
	real colvector z, u
	real rowvector cs
	real matrix out, Z, mask, S, M, SS, th, v2, mu, vv, yr, cnt, ym, sd

	n = rows(__nwsbm_tau)
	q = cols(__nwsbm_tau)
	out = J(nrep, 9, .)
	mask = J(n, n, 1)
	_diag(mask, 0)
	for (r = 1; r <= nrep; r++) {
		z = J(n, 1, 1)
		for (i = 1; i <= n; i++) {
			cs = runningsum(__nwsbm_tau[i, .])
			u = runiform(1, 1) * cs[q]
			z[i] = 1
			if (q > 1) z[i] = 1 + sum(u :> cs[1..(q - 1)])
		}
		Z = J(n, q, 0)
		for (i = 1; i <= n; i++) Z[i, z[i]] = 1
		S = Z' * (y :* mask) * Z
		M = Z' * mask * Z
		SS = Z' * ((y :* y) :* mask) * Z
		if (!directed) {
			for (a = 1; a <= q; a++) {
				S[a, a] = S[a, a] / 2
				M[a, a] = M[a, a] / 2
				SS[a, a] = SS[a, a] / 2
			}
		}
		th = J(q, q, .)
		v2 = J(q, q, .)
		for (a = 1; a <= q; a++) {
			for (b = (directed ? 1 : a); b <= q; b++) {
				if (model == 0) th[a, b] = rbeta(1, 1, 1 + S[a, b], 1 + M[a, b] - S[a, b])
				else if (model == 1) th[a, b] = rgamma(1, 1, 0.5 + S[a, b], 1 / max((M[a, b], 1e-12)))
				else {
					if (M[a, b] > 1) {
						ym = S[a, b] / M[a, b]
						v2[a, b] = (SS[a, b] - M[a, b] * ym^2) / rchi2(1, 1, M[a, b] - 1)
						if (v2[a, b] < 1e-12) v2[a, b] = 1e-12
						th[a, b] = ym + sqrt(v2[a, b] / M[a, b]) * rnormal(1, 1, 0, 1)
					}
					else {
						th[a, b] = 0
						v2[a, b] = 1
					}
				}
				if (!directed) {
					th[b, a] = th[a, b]
					v2[b, a] = v2[a, b]
				}
			}
		}
		if (model == 2 & !bvar) {
			// common variance: pool the block sums of squares
			dsum = 0
			k = 0
			for (a = 1; a <= q; a++) {
				for (b = (directed ? 1 : a); b <= q; b++) {
					if (M[a, b] > 0) {
						ym = S[a, b] / M[a, b]
						dsum = dsum + SS[a, b] - M[a, b] * ym^2
						k = k + M[a, b] - 1
					}
				}
			}
			sd = (dsum / rchi2(1, 1, max((k, 1)))) * J(q, q, 1)
			v2 = sd
			for (a = 1; a <= q; a++) for (b = (directed ? 1 : a); b <= q; b++) {
				if (M[a, b] > 0) th[a, b] = S[a, b] / M[a, b] + sqrt(v2[a, b] / M[a, b]) * rnormal(1, 1, 0, 1)
				if (!directed) th[b, a] = th[a, b]
			}
		}
		mu = th[z, z]
		if (model == 0) {
			vv = mu :* (1 :- mu)
			yr = (runiform(n, n) :< mu)
		}
		else if (model == 1) {
			vv = mu
			yr = rpoisson(1, 1, mu)
		}
		else {
			vv = v2[z, z]
			yr = rnormal(1, 1, mu, sqrt(vv))
		}
		_diag(yr, 0)
		if (!directed) yr = uppertriangle(yr, 0) + uppertriangle(yr, 0)'
		vv = vv :+ 1e-12
		dobs = sum(((y :- mu):^2 :/ vv) :* mask) / (directed ? 1 : 2)
		drep = sum(((yr :- mu):^2 :/ vv) :* mask) / (directed ? 1 : 2)
		out[r, .] = (SbmStats(yr, directed), dobs, drep)
	}
	return(out)
}

// simulation from the fitted covariate model: link(mu_ij) = link(pi[z_i, z_j]) + sum_k beta_k x_ijk (logit, log, identity), memberships drawn from alpha (or the MAP blocks)
real matrix SbmSimulateCov(real scalar directed, real scalar model, real scalar usemap, real matrix X)
{
	external real matrix __nwsbm_tau
	real scalar n, q, i
	real colvector z, u
	real rowvector cs
	real matrix pm, eta, y, mu, cv

	n = rows(__nwsbm_tau)
	q = cols(__nwsbm_tau)
	pm = st_matrix("e(pi)")
	z = J(n, 1, 1)
	if (usemap) {
		for (i = 1; i <= n; i++) z[i] = (select(1..q, __nwsbm_tau[i, .] :== max(__nwsbm_tau[i, .])))[1]
	}
	else {
		cs = runningsum(st_matrix("e(alpha)"))
		u = runiform(n, 1)
		for (i = 1; i <= n; i++) {
			z[i] = 1
			if (q > 1) z[i] = 1 + sum(u[i] :> cs[1..(q - 1)])
		}
	}
	mu = pm[z, z]
	cv = colshape(X * st_matrix("e(beta)")', n)
	if (model == 0) {
		mu = mu :* (mu :> 1e-12) :+ 1e-12 :* (mu :<= 1e-12)
		mu = mu :* (mu :< 1 - 1e-12) :+ (1 - 1e-12) :* (mu :>= 1 - 1e-12)
		eta = invlogit(logit(mu) + cv)
		y = (runiform(n, n) :< eta)
	}
	else if (model == 1) {
		mu = mu :* (mu :> 1e-12) :+ 1e-12 :* (mu :<= 1e-12)
		eta = exp(ln(mu) + cv)
		y = rpoisson(1, 1, eta)
	}
	else {
		eta = mu + cv
		y = rnormal(1, 1, eta, sqrt(st_numscalar("e(sigma2)")))
	}
	_diag(y, 0)
	if (!directed) y = uppertriangle(y, 0) + uppertriangle(y, 0)'
	return(y)
}

// ---- general fitted values and simulation for one-mode fits with degree correction, covariates and/or zero inflation ----
// SbmCtx reads the model of the last fit (e() results), the observed network y (degrees) and the covariates of the fit (__nwsbm_xk) into the externals __cx_*
void SbmCtx(real matrix y, real scalar directed)
{
	external real matrix __nwsbm_tau, __nwsbm_xk, __cx_pm, __cx_z0, __cx_s2, __cx_cv
	external real colvector __cx_to, __cx_ti
	external real scalar __cx_model, __cx_dc, __cx_dir, __cx_cov
	real scalar n, q, it, p
	real matrix E0, tw, buf, mask
	real colvector wo, wi, den

	n = rows(__nwsbm_tau)
	q = cols(__nwsbm_tau)
	__cx_dir = directed
	__cx_pm = st_matrix("e(pi)")
	__cx_model = (st_global("e(model)") == "bernoulli" ? 0 : (st_global("e(model)") == "poisson" ? 1 : (st_global("e(model)") == "gaussian" ? 2 : (st_global("e(model)") == "zipoisson" ? 3 : 4))))
	__cx_dc = (st_global("e(degreecorrected)") == "yes")
	__cx_z0 = (__cx_model >= 3 ? st_matrix("e(zeroprob)") : J(q, q, 0))
	__cx_s2 = J(q, q, 0)
	if (__cx_model == 2 | __cx_model == 4) __cx_s2 = J(q, q, st_numscalar("e(sigma2)"))
	if (st_global("e(blockvar)") == "yes") __cx_s2 = st_matrix("e(sigma2_block)")
	p = st_numscalar("e(ncov)")
	__cx_cov = (p > 0)
	__cx_cv = J(0, 0, .)
	if (__cx_cov) __cx_cv = colshape(__nwsbm_xk * st_matrix("e(beta)")', n)
	__cx_to = J(n, 1, 1)
	__cx_ti = J(n, 1, 1)
	if (__cx_dc) {
		mask = J(n, n, 1)
		_diag(mask, 0)
		wo = rowsum(y :* mask)
		wi = directed ? colsum(y :* mask)' : wo
		if (!__cx_cov) {
			__cx_to = wo
			__cx_ti = wi
		}
		else {
			E0 = exp(__cx_cv) :* mask
			__cx_to = wo :/ mean(wo)
			__cx_ti = wi :/ mean(wi)
			for (it = 1; it <= 500; it++) {
				tw = __cx_ti :* __nwsbm_tau
				buf = E0 * tw
				den = rowsum(__nwsbm_tau :* (buf * __cx_pm'))
				__cx_to = wo :/ den
				__cx_to = __cx_to :/ mean(__cx_to)
				if (directed) {
					tw = __cx_to :* __nwsbm_tau
					buf = E0' * tw
					den = rowsum(__nwsbm_tau :* (buf * __cx_pm))
					__cx_ti = wi :/ den
					__cx_ti = __cx_ti :/ mean(__cx_ti)
				}
				else __cx_ti = __cx_to
			}
		}
	}
}

// expected value of every tie when the actors are in blocks a (rows) and b (columns): an n x n matrix (diagonal not meaningful)
real matrix SbmEntry(real scalar a, real scalar b)
{
	external real matrix __cx_pm, __cx_z0, __cx_cv
	external real colvector __cx_to, __cx_ti
	external real scalar __cx_model, __cx_dc, __cx_cov
	real scalar n
	real matrix M, pv

	n = rows(__cx_to)
	pv = __cx_pm[a, b]
	if (__cx_cov) {
		if (__cx_model == 0) M = invlogit(logit(min((max((pv, 1e-12)), 1 - 1e-12))) :+ __cx_cv)
		else if (__cx_model == 1) M = max((pv, 1e-12)) :* exp(__cx_cv)
		else M = pv :+ __cx_cv
	}
	else M = J(n, n, pv)
	if (__cx_dc) M = (__cx_to * __cx_ti') :* M
	if (__cx_model >= 3) M = M :* (1 - __cx_z0[a, b])
	return(M)
}

real matrix SbmFitted2()
{
	external real matrix __nwsbm_tau
	real scalar a, b, q
	real matrix P

	q = cols(__nwsbm_tau)
	P = J(rows(__nwsbm_tau), rows(__nwsbm_tau), 0)
	for (a = 1; a <= q; a++) for (b = 1; b <= q; b++) P = P + (__nwsbm_tau[., a] * __nwsbm_tau[., b]') :* SbmEntry(a, b)
	_diag(P, 0)
	return(P)
}

real matrix SbmSimulate2(real scalar usemap)
{
	external real matrix __nwsbm_tau, __cx_pm, __cx_z0, __cx_s2, __cx_cv
	external real colvector __cx_to, __cx_ti
	external real scalar __cx_model, __cx_dc, __cx_dir, __cx_cov
	real scalar n, q, i, a, b
	real colvector z, u
	real rowvector cs
	real matrix mu, y, s2, zm, Mb, Ib

	n = rows(__nwsbm_tau)
	q = cols(__nwsbm_tau)
	z = J(n, 1, 1)
	if (usemap) {
		for (i = 1; i <= n; i++) z[i] = (select(1..q, __nwsbm_tau[i, .] :== max(__nwsbm_tau[i, .])))[1]
	}
	else {
		cs = runningsum(st_matrix("e(alpha)"))
		u = runiform(n, 1)
		for (i = 1; i <= n; i++) {
			z[i] = 1
			if (q > 1) z[i] = 1 + sum(u[i] :> cs[1..(q - 1)])
		}
	}
	mu = J(n, n, 0)
	for (a = 1; a <= q; a++) {
		for (b = 1; b <= q; b++) {
			Mb = SbmEntry(a, b)
			Ib = (z :== a) * (z :== b)'
			mu = mu + Mb :* Ib
		}
	}
	if (__cx_model >= 3) {
		// mu holds (1 - z0) times the mean of the count / Gaussian part: divide it back out for the draw
		zm = __cx_z0[z, z]
		mu = mu :/ (1 :- zm)
	}
	if (__cx_model == 0) y = (runiform(n, n) :< mu)
	else if (__cx_model == 1 | __cx_model == 3) y = rpoisson(1, 1, mu)
	else {
		s2 = __cx_s2[z, z]
		y = rnormal(1, 1, mu, sqrt(s2))
	}
	if (__cx_model >= 3) y = y :* (runiform(n, n) :>= zm)
	_diag(y, 0)
	if (!__cx_dir) y = uppertriangle(y, 0) + uppertriangle(y, 0)'
	return(y)
}

// ---- multiplex and dynamic fits: memberships drawn from the fitted model, one network per layer / wave ----
real colvector SbmDrawZ(real scalar usemap)
{
	external real matrix __nwsbm_tau
	real scalar n, q, i
	real colvector z, u
	real rowvector cs

	n = rows(__nwsbm_tau)
	q = cols(__nwsbm_tau)
	z = J(n, 1, 1)
	if (usemap) {
		for (i = 1; i <= n; i++) z[i] = (select(1..q, __nwsbm_tau[i, .] :== max(__nwsbm_tau[i, .])))[1]
	}
	else {
		cs = runningsum(st_matrix("e(alpha)"))
		u = runiform(n, 1)
		for (i = 1; i <= n; i++) {
			z[i] = 1
			if (q > 1) z[i] = 1 + sum(u[i] :> cs[1..(q - 1)])
		}
	}
	return(z)
}

// layer l of a multiplex fit drawn given the blocks z (fam 0 Bernoulli, 1 Poisson, 2 Gaussian)
real matrix SbmMultiSim(real scalar l, real colvector z, real scalar fam, real scalar dir)
{
	real scalar n
	real matrix mu, y

	n = rows(z)
	mu = st_matrix("e(pi" + strofreal(l) + ")")[z, z]
	if (fam == 0) y = (runiform(n, n) :< mu)
	else if (fam == 1) y = rpoisson(1, 1, mu)
	else if (st_global("e(blockvar)") == "yes") y = rnormal(1, 1, mu, sqrt(st_matrix("e(sigma2_" + strofreal(l) + ")")[z, z]))
	else y = rnormal(1, 1, mu, sqrt(st_matrix("e(sigma2)")[l]))
	_diag(y, 0)
	if (!dir) y = uppertriangle(y, 0) + uppertriangle(y, 0)'
	return(y)
}

// blocks of every actor in every wave of a dynamic fit: the most probable ones (usemap) or a draw of the Markov chain
real matrix SbmDynZ(real scalar usemap)
{
	external real matrix __nwsbm_zdyn
	real scalar n, T, q, i, t
	real matrix Z, tr
	real rowvector cs, al

	if (usemap) return(__nwsbm_zdyn)
	n = rows(__nwsbm_zdyn)
	T = cols(__nwsbm_zdyn)
	al = st_matrix("e(alpha)")
	q = cols(al)
	tr = st_matrix("e(trans)")
	Z = J(n, T, 1)
	for (i = 1; i <= n; i++) {
		cs = runningsum(al)
		Z[i, 1] = 1
		if (q > 1) Z[i, 1] = 1 + sum(runiform(1, 1) :> cs[1..(q - 1)])
		for (t = 2; t <= T; t++) {
			cs = runningsum(tr[Z[i, t - 1], .])
			Z[i, t] = 1
			if (q > 1) Z[i, t] = 1 + sum(runiform(1, 1) :> cs[1..(q - 1)])
		}
	}
	return(Z)
}

real matrix SbmDynSim(real scalar t, real matrix Z, real scalar dir)
{
	real scalar n
	real matrix mu, y

	n = rows(Z)
	mu = st_matrix("e(pi" + strofreal(t) + ")")[Z[., t], Z[., t]]
	y = (runiform(n, n) :< mu)
	_diag(y, 0)
	if (!dir) y = uppertriangle(y, 0) + uppertriangle(y, 0)'
	return(y)
}

real matrix SbmFitted_dyn(real scalar t)
{
	external real matrix __nwsbm_zdyn
	real matrix P

	P = st_matrix("e(pi" + strofreal(t) + ")")[__nwsbm_zdyn[., t], __nwsbm_zdyn[., t]]
	_diag(P, 0)
	return(P)
}

// ---- posterior predictive check for fits with degree correction, covariates and/or zero inflation, and for multiplex layers:
// memberships are drawn from the posterior membership probabilities, the parameters are held at their estimates (these models have no conjugate posterior)
real colvector SbmPostZ()
{
	external real matrix __nwsbm_tau
	real scalar n, q, i
	real colvector z
	real rowvector cs

	n = rows(__nwsbm_tau)
	q = cols(__nwsbm_tau)
	z = J(n, 1, 1)
	for (i = 1; i <= n; i++) {
		cs = runningsum(__nwsbm_tau[i, .])
		z[i] = 1
		if (q > 1) z[i] = 1 + sum(runiform(1, 1) * cs[q] :> cs[1..(q - 1)])
	}
	return(z)
}

// one-mode fit (general): nrep replicates; columns: seven statistics, observed and replicated Pearson discrepancy
real matrix SbmPPC2(real matrix y, real scalar directed, real scalar nrep)
{
	external real matrix __nwsbm_tau, __cx_pm, __cx_z0, __cx_s2
	external real scalar __cx_model
	real scalar n, q, r, a, b
	real colvector z
	real matrix out, mask, mc, zm, vv, yr, Mb, Ib, s2, mean_, v

	n = rows(__nwsbm_tau)
	q = cols(__nwsbm_tau)
	out = J(nrep, 9, .)
	mask = J(n, n, 1)
	_diag(mask, 0)
	for (r = 1; r <= nrep; r++) {
		z = SbmPostZ()
		mc = J(n, n, 0)
		for (a = 1; a <= q; a++) {
			for (b = 1; b <= q; b++) {
				Ib = (z :== a) * (z :== b)'
				mc = mc + SbmEntry(a, b) :* Ib
			}
		}
		zm = __cx_z0[z, z]
		s2 = __cx_s2[z, z]
		if (__cx_model >= 3) mc = mc :/ (1 :- zm)
		if (__cx_model == 0) {
			vv = mc :* (1 :- mc)
			yr = (runiform(n, n) :< mc)
			mean_ = mc
		}
		else if (__cx_model == 1) {
			vv = mc
			yr = rpoisson(1, 1, mc)
			mean_ = mc
		}
		else if (__cx_model == 2) {
			vv = s2
			yr = rnormal(1, 1, mc, sqrt(s2))
			mean_ = mc
		}
		else if (__cx_model == 3) {
			vv = (1 :- zm) :* mc :* (1 :+ zm :* mc)
			yr = rpoisson(1, 1, mc) :* (runiform(n, n) :>= zm)
			mean_ = (1 :- zm) :* mc
		}
		else {
			vv = (1 :- zm) :* (s2 :+ zm :* mc:^2)
			yr = rnormal(1, 1, mc, sqrt(s2)) :* (runiform(n, n) :>= zm)
			mean_ = (1 :- zm) :* mc
		}
		_diag(yr, 0)
		if (!directed) yr = uppertriangle(yr, 0) + uppertriangle(yr, 0)'
		vv = vv :+ 1e-12
		out[r, .] = (SbmStats(yr, directed), sum(((y :- mean_):^2 :/ vv) :* mask) / (directed ? 1 : 2), sum(((yr :- mean_):^2 :/ vv) :* mask) / (directed ? 1 : 2))
	}
	return(out)
}

// layer l of a multiplex fit given blocks z: replicate statistics and discrepancies (fam 0/1/2)
real rowvector SbmPPCl(real matrix y, real scalar l, real colvector z, real scalar fam, real scalar dir)
{
	real scalar n
	real matrix mu, yr, vv, mask

	n = rows(z)
	mu = st_matrix("e(pi" + strofreal(l) + ")")[z, z]
	mask = J(n, n, 1)
	_diag(mask, 0)
	if (fam == 0) {
		vv = mu :* (1 :- mu)
		yr = (runiform(n, n) :< mu)
	}
	else if (fam == 1) {
		vv = mu
		yr = rpoisson(1, 1, mu)
	}
	else {
		if (st_global("e(blockvar)") == "yes") vv = st_matrix("e(sigma2_" + strofreal(l) + ")")[z, z]
		else vv = J(n, n, st_matrix("e(sigma2)")[l])
		yr = rnormal(1, 1, mu, sqrt(vv))
	}
	_diag(yr, 0)
	if (!dir) yr = uppertriangle(yr, 0) + uppertriangle(yr, 0)'
	vv = vv :+ 1e-12
	return((SbmStats(yr, dir), sum(((y :- mu):^2 :/ vv) :* mask) / (dir ? 1 : 2), sum(((yr :- mu):^2 :/ vv) :* mask) / (dir ? 1 : 2)))
}

end
