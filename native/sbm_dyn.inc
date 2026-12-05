/* ====================================================================================================================
   Dynamic stochastic block model for binary networks observed at T times on the same actors (code 30): every actor follows a Markov chain over the
   blocks (transition matrix trans, start/arrival distribution alpha), the tie of a pair depends on the blocks of the two actors at that time through
   a connectivity matrix (time-varying, or constant over time with fixedparam). Variational EM of Matias and Miele (2017) as in R dynsbm (the
   filtering form: conditional transition probabilities taut and marginals taum), complete-data log likelihood at the MAP blocks, and the ICL of
   dynsbm: ICL = LKL - 1/2 Q(Q-1) log(N(T-1)) - 1/2 Q log(N(N-1)T/2) - 1/4 Q(Q-1) T log(N(N-1)/2).
   Input (column v1): protocol, n, directed, T, Qmin, Qmax, seed, restarts, fixedparam, then the T n x n matrices (time-major, row-major; > 0 is a tie).
   Output (column v2): per Q: ICL, LKL, J, Q, iterations, trans (Q x Q), alpha (Q), beta (T x Q x Q, probability of a tie), MAP blocks (T x n, time-major).
   ==================================================================================================================== */
#define DPREC 1e-10
typedef struct {
	int n, T, Q, directed, fixedp;
	double **Y;                         /* T matrices n x n, 1 for a tie */
	double *tau1, *taut, *taum;        /* tau1 [n][Q]; taut [T-1][n][Q][Q]; taum [T-1][n][Q] */
	double *trans, *alpha, *lb, *l1b;  /* trans [Q][Q]; alpha [Q]; lb = log P(no tie), l1b = log P(tie), both [T][Q][Q] */
} Dyn;

static double *dyn_tm(const Dyn *d, int t, int i) { return t == 0 ? d->tau1 + (size_t)i * d->Q : d->taum + ((size_t)(t - 1) * d->n + i) * d->Q; }
static double dyn_ld(const Dyn *d, int t, int q, int l, double y) { size_t k = ((size_t)t * d->Q + q) * d->Q + l; return y > 0 ? d->l1b[k] : d->lb[k]; }

static void dyn_correct(Dyn *d) {
	int n = d->n, Q = d->Q, T = d->T, i, q, qp, t;
	for (i = 0; i < n; i++) { double s = 0; for (q = 0; q < Q; q++) { double *x = d->tau1 + (size_t)i * Q + q; if (*x < DPREC) *x = DPREC; s += *x; } for (q = 0; q < Q; q++) d->tau1[(size_t)i * Q + q] /= s; }
	for (t = 1; t < T; t++) for (i = 0; i < n; i++) for (q = 0; q < Q; q++) {
		double s = 0; double *r = d->taut + (((size_t)(t - 1) * n + i) * Q + q) * Q;
		for (qp = 0; qp < Q; qp++) { if (r[qp] < DPREC) r[qp] = DPREC; s += r[qp]; }
		for (qp = 0; qp < Q; qp++) r[qp] /= s;
	}
}
static void dyn_marginals(Dyn *d) {
	int n = d->n, Q = d->Q, T = d->T, i, q, qp, t;
	for (t = 1; t < T; t++) for (i = 0; i < n; i++) {
		double *m = d->taum + ((size_t)(t - 1) * n + i) * Q, s = 0; const double *prev = dyn_tm(d, t - 1, i);
		for (qp = 0; qp < Q; qp++) { m[qp] = 0; for (q = 0; q < Q; q++) m[qp] += prev[q] * d->taut[(((size_t)(t - 1) * n + i) * Q + q) * Q + qp]; }
		for (qp = 0; qp < Q; qp++) { if (m[qp] < DPREC) m[qp] = DPREC; s += m[qp]; }
		for (qp = 0; qp < Q; qp++) m[qp] /= s;
	}
}

static void dyn_theta(Dyn *d) {
	int n = d->n, Q = d->Q, T = d->T, i, j, q, l, t, dir = d->directed;
	size_t QQ = (size_t)Q * Q;
	double *zero = calloc((size_t)T * QQ, sizeof(double)), *sum = calloc((size_t)T * QQ, sizeof(double));
	for (t = 0; t < T; t++) for (i = 0; i < n; i++) for (j = 0; j < i; j++) {
		const double *ti = dyn_tm(d, t, i), *tj = dyn_tm(d, t, j);
		for (q = 0; q < Q; q++) for (l = 0; l < Q; l++) {
			int ts = d->fixedp ? 0 : t;
			double w1 = ti[q] * tj[l];
			if (dir) {
				zero[ts * QQ + q * Q + l] += (d->Y[t][i * n + j] > 0 ? 0 : w1); sum[ts * QQ + q * Q + l] += w1;
				{ double w2 = tj[q] * ti[l]; zero[ts * QQ + q * Q + l] += (d->Y[t][j * n + i] > 0 ? 0 : w2); sum[ts * QQ + q * Q + l] += w2; }
			} else {
				/* undirected: the block pair {q, l} with q >= l collects both orientations */
				if (q >= l) {
					double w = ti[q] * tj[l] + (q != l ? ti[l] * tj[q] : 0.0);
					if (q == l) w = ti[q] * tj[q];
					zero[ts * QQ + q * Q + l] += (d->Y[t][i * n + j] > 0 ? 0 : w); sum[ts * QQ + q * Q + l] += w;
				}
			}
		}
	}
	for (t = 0; t < T; t++) for (q = 0; q < Q; q++) for (l = 0; l < Q; l++) {
		int ts = d->fixedp ? 0 : t, qq = q, ll = l;
		double b;
		if (!dir && l > q) { qq = l; ll = q; }
		/* the diagonal is constant over time in dynsbm (pooled over all times) */
		if (q == l && !d->fixedp) {
			double z = 0, s = 0; int tt; for (tt = 0; tt < T; tt++) { z += zero[tt * QQ + q * Q + q]; s += sum[tt * QQ + q * Q + q]; }
			b = s > 0 ? z / s : 0.5;
		} else b = sum[ts * QQ + qq * Q + ll] > 0 ? zero[ts * QQ + qq * Q + ll] / sum[ts * QQ + qq * Q + ll] : 0.5;
		if (b < DPREC) b = DPREC; if (b > 1 - DPREC) b = 1 - DPREC;
		d->lb[((size_t)t * Q + q) * Q + l] = log(b); d->l1b[((size_t)t * Q + q) * Q + l] = log(1 - b);
	}
	free(zero); free(sum);
}

static void dyn_trans(Dyn *d) {
	int n = d->n, Q = d->Q, T = d->T, i, q, qp, t;
	double *den = calloc((size_t)Q * Q, sizeof(double));
	if (Q == 1) { d->trans[0] = 1; free(den); return; }
	for (q = 0; q < Q * Q; q++) d->trans[q] = 0;
	for (t = 1; t < T; t++) for (i = 0; i < n; i++) { const double *pm = dyn_tm(d, t - 1, i);
		for (q = 0; q < Q; q++) for (qp = 0; qp < Q; qp++) { d->trans[q * Q + qp] += d->taut[(((size_t)(t - 1) * n + i) * Q + q) * Q + qp] * pm[q]; den[q * Q + qp] += pm[q]; } }
	for (q = 0; q < Q; q++) {
		double s = 0;
		for (qp = 0; qp < Q; qp++) { d->trans[q * Q + qp] = den[q * Q + qp] > 0 ? d->trans[q * Q + qp] / den[q * Q + qp] : 0; s += d->trans[q * Q + qp]; }
		if (s > 0) for (qp = 0; qp < Q; qp++) d->trans[q * Q + qp] /= s;
		for (qp = 0; qp < Q; qp++) if (d->trans[q * Q + qp] < DPREC) d->trans[q * Q + qp] = DPREC;
		s = 0; for (qp = 0; qp < Q; qp++) s += d->trans[q * Q + qp];
		for (qp = 0; qp < Q; qp++) d->trans[q * Q + qp] /= s;
	}
	free(den);
}
static void dyn_stationary(Dyn *d) {
	int n = d->n, Q = d->Q, T = d->T, i, q, t; double s = 0;
	if (Q == 1) { d->alpha[0] = 1; return; }
	for (q = 0; q < Q; q++) { d->alpha[q] = 0; for (t = 0; t < T; t++) for (i = 0; i < n; i++) d->alpha[q] += dyn_tm(d, t, i)[q]; if (d->alpha[q] < DPREC) d->alpha[q] = DPREC; s += d->alpha[q]; }
	for (q = 0; q < Q; q++) d->alpha[q] /= s;
}

static void dyn_etau(Dyn *d) {
	int n = d->n, Q = d->Q, T = d->T, i, j, q, qp, l, t, dir = d->directed;
	double *n1 = calloc((size_t)n * Q, sizeof(double)), *nt = calloc((size_t)(T > 1 ? T - 1 : 1) * n * Q * Q, sizeof(double)), *lp = malloc(sizeof(double) * Q);
	if (Q == 1) { free(n1); free(nt); free(lp); return; }
	for (t = 0; t < T; t++) for (i = 0; i < n; i++) {
		for (qp = 0; qp < Q; qp++) {
			double s = 0;
			for (j = 0; j < n; j++) if (j != i) {
				const double *tj = dyn_tm(d, t, j);
				for (l = 0; l < Q; l++) { s += tj[l] * dyn_ld(d, t, qp, l, d->Y[t][i * n + j]); if (dir) s += tj[l] * dyn_ld(d, t, l, qp, d->Y[t][j * n + i]); }
			}
			lp[qp] = s;
		}
		if (t == 0) {
			double m = -1e300, sm = 0;
			for (qp = 0; qp < Q; qp++) { lp[qp] += log(d->alpha[qp]); if (lp[qp] > m) m = lp[qp]; }
			for (qp = 0; qp < Q; qp++) { lp[qp] = exp(lp[qp] - m); sm += lp[qp]; }
			for (qp = 0; qp < Q; qp++) n1[(size_t)i * Q + qp] = lp[qp] / sm;
		} else {
			for (q = 0; q < Q; q++) {
				double m = -1e300, sm = 0, *r = nt + (((size_t)(t - 1) * n + i) * Q + q) * Q;
				for (qp = 0; qp < Q; qp++) { r[qp] = lp[qp] + log(d->trans[q * Q + qp]); if (r[qp] > m) m = r[qp]; }
				for (qp = 0; qp < Q; qp++) { r[qp] = exp(r[qp] - m); sm += r[qp]; }
				for (qp = 0; qp < Q; qp++) r[qp] /= sm;
			}
		}
	}
	memcpy(d->tau1, n1, sizeof(double) * (size_t)n * Q);
	if (T > 1) memcpy(d->taut, nt, sizeof(double) * (size_t)(T - 1) * n * Q * Q);
	free(n1); free(nt); free(lp);
	dyn_correct(d); dyn_marginals(d);
}

static double dyn_J(const Dyn *d) {
	int n = d->n, Q = d->Q, T = d->T, i, j, q, qp, l, t; double J = 0;
	for (i = 0; i < n; i++) for (q = 0; q < Q; q++) J += d->tau1[(size_t)i * Q + q] * (log(d->alpha[q]) - log(d->tau1[(size_t)i * Q + q]));
	for (t = 1; t < T; t++) for (i = 0; i < n; i++) { const double *pm = dyn_tm(d, t - 1, i);
		for (q = 0; q < Q; q++) for (qp = 0; qp < Q; qp++) { double x = d->taut[(((size_t)(t - 1) * n + i) * Q + q) * Q + qp]; J += pm[q] * x * (log(d->trans[q * Q + qp]) - log(x)); } }
	for (t = 0; t < T; t++) for (i = 0; i < n; i++) for (j = 0; j < i; j++) { const double *ti = dyn_tm(d, t, i), *tj = dyn_tm(d, t, j);
		for (q = 0; q < Q; q++) for (l = 0; l < Q; l++) { J += ti[q] * tj[l] * dyn_ld(d, t, q, l, d->Y[t][i * n + j]); if (d->directed) J += ti[q] * tj[l] * dyn_ld(d, t, l, q, d->Y[t][j * n + i]); } }
	return J;
}

static void dyn_map(const Dyn *d, int *z) {
	int n = d->n, Q = d->Q, T = d->T, i, q, t;
	for (t = 0; t < T; t++) for (i = 0; i < n; i++) { const double *m = dyn_tm(d, t, i); double b = 0; int bq = 0; for (q = 0; q < Q; q++) if (m[q] > b) { b = m[q]; bq = q; } z[(size_t)t * n + i] = bq; }
}

static double dyn_lkl(const Dyn *d, const int *z) {
	int n = d->n, Q = d->Q, T = d->T, i, j, t; double L = 0; (void)Q;
	for (i = 0; i < n; i++) L += log(d->alpha[z[i]]);
	for (t = 1; t < T; t++) for (i = 0; i < n; i++) L += log(d->trans[z[(size_t)(t - 1) * n + i] * d->Q + z[(size_t)t * n + i]]);
	for (t = 0; t < T; t++) for (i = 0; i < n; i++) for (j = 0; j < i; j++) {
		L += dyn_ld(d, t, z[(size_t)t * n + i], z[(size_t)t * n + j], d->Y[t][i * n + j]);
		if (d->directed) L += dyn_ld(d, t, z[(size_t)t * n + j], z[(size_t)t * n + i], d->Y[t][j * n + i]);
	}
	return L;
}

/* EM as in dynsbm: at most nbit outer iterations; inner fixed-point sweeps of the E step; stops on a relative change below 1e-4 or a decrease */
static int dyn_em(Dyn *d, int nbit) {
	double prev = dyn_J(d); int it = 0, eff = 0;
	while (it < nbit) {
		int itfp = 0; double pfp = prev;
		while (itfp < 10) {
			dyn_etau(d);
			if (itfp % 3 == 0) { double nf = dyn_J(d); if (fabs((pfp - nf) / pfp) < 1e-4) itfp = 10; else { pfp = nf; itfp++; } } else itfp++;
		}
		dyn_trans(d); dyn_stationary(d); dyn_theta(d);
		{ double nl = dyn_J(d); eff++; if (fabs((prev - nl) / prev) < 1e-4) it = nbit; if (prev > nl) it = nbit; prev = nl; }
		it++;
	}
	return eff;
}

static void dyn_alloc(Dyn *d, int n, int T, int Q, int directed, int fixedp) {
	size_t Tm = T > 1 ? T - 1 : 1;
	d->n = n; d->T = T; d->Q = Q; d->directed = directed; d->fixedp = fixedp;
	d->tau1 = calloc((size_t)n * Q, sizeof(double)); d->taut = calloc(Tm * n * Q * Q, sizeof(double)); d->taum = calloc(Tm * n * Q, sizeof(double));
	d->trans = calloc((size_t)Q * Q, sizeof(double)); d->alpha = calloc(Q, sizeof(double)); d->lb = calloc((size_t)T * Q * Q, sizeof(double)); d->l1b = calloc((size_t)T * Q * Q, sizeof(double));
}
static void dyn_free(Dyn *d) { free(d->tau1); free(d->taut); free(d->taum); free(d->trans); free(d->alpha); free(d->lb); free(d->l1b); }
static void dyn_init(Dyn *d, const int *lab) {
	int n = d->n, Q = d->Q, T = d->T, i, q, t;
	size_t Tm = T > 1 ? T - 1 : 1;
	memset(d->tau1, 0, sizeof(double) * (size_t)n * Q); memset(d->taut, 0, sizeof(double) * Tm * n * Q * Q);
	for (i = 0; i < n; i++) d->tau1[(size_t)i * Q + lab[i]] = 1;
	for (t = 1; t < T; t++) for (i = 0; i < n; i++) for (q = 0; q < Q; q++) d->taut[(((size_t)(t - 1) * n + i) * Q + q) * Q + lab[i]] = 1;
	dyn_correct(d); dyn_marginals(d); dyn_theta(d);
	for (q = 0; q < Q; q++) d->alpha[q] = 1.0 / Q;
	for (q = 0; q < Q * Q; q++) d->trans[q] = 1.0 / Q;
}

static int dyn_entry(void) {
	ST_double v; int n, directed, T, Qmin, Qmax, restarts, fixedp, t, Q, r, i, j; unsigned long long seed; Dyn best, cur, prevbest; Rng rng; double *out; long off = 0, tot, cnt, NN;
	double **Y; int *lab, *z; double *V; int dim;
	SF_vdata(1, 1, &v); if (v != SBM_PROTOCOL) { SF_error("sbm_vem: protocol mismatch\n"); return 198; }
	SF_vdata(1, 2, &v); n = (int)v; SF_vdata(1, 3, &v); directed = (int)v; SF_vdata(1, 4, &v); T = (int)v;
	SF_vdata(1, 5, &v); Qmin = (int)v; SF_vdata(1, 6, &v); Qmax = (int)v; SF_vdata(1, 7, &v); seed = (unsigned long long)v; SF_vdata(1, 8, &v); restarts = (int)v; SF_vdata(1, 9, &v); fixedp = (int)v;
	if (n < 3 || T < 1 || T > 200 || Qmin < 1 || Qmax < Qmin || Qmax > n) { SF_error("sbm_vem: invalid dynamic block\n"); return 198; }
	NN = (long)n * n; Y = calloc(T, sizeof(double *));
	for (t = 0; t < T; t++) { Y[t] = calloc(NN, sizeof(double)); for (i = 0; i < n; i++) for (j = 0; j < n; j++) if (i != j) { SF_vdata(1, (ST_int)(9 + (long)t * NN + (long)i * n + j + 1), &v); Y[t][(long)i * n + j] = (!SF_is_missing(v) && v > 0) ? 1.0 : 0.0; } }
	dim = T * n * (directed ? 2 : 1); V = malloc(sizeof(double) * (size_t)n * dim);
	for (i = 0; i < n; i++) { int c = 0; for (t = 0; t < T; t++) { for (j = 0; j < n; j++) V[(size_t)i * dim + c++] = Y[t][(long)i * n + j]; if (directed) for (j = 0; j < n; j++) V[(size_t)i * dim + c++] = Y[t][(long)j * n + i]; } }
	tot = 0; for (Q = Qmin; Q <= Qmax; Q++) tot += 5 + (long)Q * Q + Q + (long)T * Q * Q + (long)T * n;
	out = malloc(sizeof(double) * tot); rng_seed(&rng, seed); lab = malloc(sizeof(int) * n); z = malloc(sizeof(int) * (size_t)T * n);
	for (Q = Qmin; Q <= Qmax; Q++) {
		double bestl = -1e300; int bestset = 0; int *initbest = malloc(sizeof(int) * n);
		for (r = 0; r <= restarts; r++) {
			if (r == 0) kmeans(V, dim, dim, NULL, n, Q, 0, lab, &rng); else kmeans(V, dim, dim, NULL, n, Q, 1, lab, &rng);
			dyn_alloc(&cur, n, T, Q, directed, fixedp); cur.Y = Y; dyn_init(&cur, lab); dyn_em(&cur, 5); dyn_map(&cur, z);
			{ double l = dyn_lkl(&cur, z); if (!bestset || l > bestl) { bestl = l; bestset = 1; memcpy(initbest, lab, sizeof(int) * n); } }
			dyn_free(&cur);
		}
		dyn_alloc(&best, n, T, Q, directed, fixedp); best.Y = Y; dyn_init(&best, initbest); cnt = dyn_em(&best, 20); dyn_map(&best, z);
		{
			double lkl = dyn_lkl(&best, z), J = dyn_J(&best), N = n, icl, pen;
			pen = 0.5 * Q * log(N * (N - 1) * T / 2) + 0.25 * Q * (Q - 1) * T * log(N * (N - 1) / 2);
			if (directed) { /* dynsbm does not change the penalty for directed networks */ }
			icl = lkl - (T > 1 ? 0.5 * Q * (Q - 1) * log(N * (T - 1)) : 0.0) - pen;
			out[off++] = icl; out[off++] = lkl; out[off++] = J; out[off++] = Q; out[off++] = (double)cnt;
			for (i = 0; i < Q * Q; i++) out[off++] = best.trans[i];
			for (i = 0; i < Q; i++) out[off++] = best.alpha[i];
			for (t = 0; t < T; t++) for (i = 0; i < Q * Q; i++) out[off++] = 1 - exp(best.lb[(size_t)t * Q * Q + i]);
			for (i = 0; i < T * n; i++) out[off++] = z[i] + 1;
		}
		dyn_free(&best); free(initbest);
	}
	(void)prevbest;
	for (i = 0; i < off; i++) SF_vstore(2, (ST_int)(i + 1), (ST_double)out[i]);
	for (t = 0; t < T; t++) free(Y[t]);
	free(Y); free(V); free(out); free(lab); free(z);
	return 0;
}

