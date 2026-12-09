/* ====================================================================================================================
   Multipartite and multiplex-bipartite stochastic block model (code 25), R sbm estimateMultipartiteSBM / estimateMultiplexSBM of bipartite networks
   (which call GREMLINS): K functional groups of actors (every actor belongs to one group), a block structure per group (Q_k blocks), and M networks,
   each between two groups (a bipartite network, group A rows and group B columns) or inside one group (a one-mode network, directed or not); every
   network has its own family (0 Bernoulli, 1 Poisson, 2 Gaussian) and one block parameter matrix (Q_A x Q_B). The networks are independent given the
   blocks. Variational EM as in the one-layer model (code 20 is the special case of one group and several one-mode networks).
   ICL = PL - 1/2 [ sum_m npar_m log(ndata_m) + sum_k (Q_k - 1) log n_k ]  (GREMLINS compLikICLInt: PL without the entropy; npar_m = Q_A Q_B,
   Q(Q+1)/2 or Q^2, times 2 for a Gaussian network with block variances (flag bvar) or plus one variance for a Gaussian network otherwise).
   Input (column v1): protocol, K, M, seed, restarts, flags (bit 0 self-loops, bit 1 block variances), 0; then n_k (K), Qmin_k (K), Qmax_k (K); then per
   network A, B (1-based groups), directed, family; then the matrices (n_A x n_B, row-major, missing = Stata missing).
   Output (column v2): for every cell of the grid Qmin_1..Qmax_1 x ... (the last group varies fastest): ICL, J, PL, H, npar, Q_1..Q_K, tau_k (n_k x Q_k,
   k = 1..K), per network pi (Q_A x Q_B) [, block variances], sigma2, then alpha_k (Q_k, k = 1..K).
   ==================================================================================================================== */
typedef struct {
	int A, B, dir, fam, nA, nB, one;           /* one: one-mode (A == B) */
	double *Y, *Yt, *Y2, *Y2t, *M, *Mt;       /* data (0 where missing or diagonal), transposes, squares (Gaussian), observation masks */
	double ndata;
} PNet;

typedef struct { int K, M, loops, bvar; int *n; PNet *net; } Pm;

typedef struct { int *Q; double **tau, **alpha, **pi, **s2b; double *s2; double PL, H, J, icl, npar; } PFit;

static void pfit_alloc(const Pm *g, PFit *f, const int *Q) {
	int k, m;
	f->Q = malloc(sizeof(int) * g->K); memcpy(f->Q, Q, sizeof(int) * g->K);
	f->tau = calloc(g->K, sizeof(double *)); f->alpha = calloc(g->K, sizeof(double *));
	for (k = 0; k < g->K; k++) { f->tau[k] = calloc((size_t)g->n[k] * Q[k], sizeof(double)); f->alpha[k] = calloc(Q[k], sizeof(double)); }
	f->pi = calloc(g->M, sizeof(double *)); f->s2b = calloc(g->M, sizeof(double *)); f->s2 = calloc(g->M, sizeof(double));
	for (m = 0; m < g->M; m++) {
		size_t c = (size_t)Q[g->net[m].A - 1] * Q[g->net[m].B - 1];
		f->pi[m] = calloc(c, sizeof(double)); f->s2b[m] = g->bvar ? calloc(c, sizeof(double)) : NULL;
	}
}
static void pfit_free(const Pm *g, PFit *f) {
	int k, m;
	for (k = 0; k < g->K; k++) { free(f->tau[k]); free(f->alpha[k]); }
	for (m = 0; m < g->M; m++) { free(f->pi[m]); free(f->s2b[m]); }
	free(f->tau); free(f->alpha); free(f->pi); free(f->s2b); free(f->s2); free(f->Q); memset(f, 0, sizeof(*f));
}

/* M step: block parameters of every network, proportions; returns PL */
static double mp_mstep(const Pm *g, PFit *f) {
	int k, m, a, b, i, nmax = 0;
	double pl = 0, *U, *Vv, *W;
	for (k = 0; k < g->K; k++) if (g->n[k] > nmax) nmax = g->n[k];
	{ int qmax = 0; for (k = 0; k < g->K; k++) if (f->Q[k] > qmax) qmax = f->Q[k]; U = malloc(sizeof(double) * (size_t)nmax * qmax); Vv = malloc(sizeof(double) * (size_t)nmax * qmax); W = malloc(sizeof(double) * (size_t)nmax * qmax); }
	for (k = 0; k < g->K; k++) {
		int Q = f->Q[k], n = g->n[k];
		for (a = 0; a < Q; a++) { double s = 0; for (i = 0; i < n; i++) s += f->tau[k][(size_t)i * Q + a]; f->alpha[k][a] = s / n; }
		for (i = 0; i < n; i++) for (a = 0; a < Q; a++) { double t = f->tau[k][(size_t)i * Q + a]; pl += t * log(t > 1e-300 ? f->alpha[k][a] : 1.0); }
	}
	for (m = 0; m < g->M; m++) {
		const PNet *e = &g->net[m];
		int QA = f->Q[e->A - 1], QB = f->Q[e->B - 1], nA = e->nA, nB = e->nB;
		const double *tA = f->tau[e->A - 1], *tB = f->tau[e->B - 1];
		double scale = (e->one && !e->dir) ? 0.5 : 1.0, totN = 0, rss = 0;
		double *Am = calloc((size_t)QA * QB, sizeof(double)), *N = calloc((size_t)QA * QB, sizeof(double)), *S2 = calloc((size_t)QA * QB, sizeof(double));
		dmm(e->Y, nA, nB, tB, QB, U);
		for (a = 0; a < QA; a++) for (b = 0; b < QB; b++) { double s = 0; for (i = 0; i < nA; i++) s += tA[(size_t)i * QA + a] * U[(size_t)i * QB + b]; Am[a * QB + b] = s; }
		dmm(e->M, nA, nB, tB, QB, Vv);
		for (a = 0; a < QA; a++) for (b = 0; b < QB; b++) { double s = 0; for (i = 0; i < nA; i++) s += tA[(size_t)i * QA + a] * Vv[(size_t)i * QB + b]; N[a * QB + b] = s; totN += s; }
		if (e->fam == 2) {
			dmm(e->Y2, nA, nB, tB, QB, W);
			for (a = 0; a < QA; a++) for (b = 0; b < QB; b++) { double s = 0; for (i = 0; i < nA; i++) s += tA[(size_t)i * QA + a] * W[(size_t)i * QB + b]; S2[a * QB + b] = s; }
		}
		for (a = 0; a < QA * QB; a++) f->pi[m][a] = mclamp(N[a] > 1e-12 ? Am[a] / N[a] : 0.0, e->fam);
		if (e->fam == 2) {
			for (a = 0; a < QA * QB; a++) rss += S2[a] - 2 * f->pi[m][a] * Am[a] + f->pi[m][a] * f->pi[m][a] * N[a];
			f->s2[m] = totN > 0 ? rss / totN : 1.0; if (f->s2[m] < 1e-8) f->s2[m] = 1e-8;
			if (g->bvar) for (a = 0; a < QA * QB; a++) {
				double r = S2[a] - 2 * f->pi[m][a] * Am[a] + f->pi[m][a] * f->pi[m][a] * N[a];
				f->s2b[m][a] = N[a] > 1e-12 ? r / N[a] : 1.0; if (f->s2b[m][a] < 1e-8) f->s2b[m][a] = 1e-8;
			}
		}
		for (a = 0; a < QA * QB; a++) {
			double p = f->pi[m][a];
			if (e->fam == 0) pl += scale * (Am[a] * log(p) + (N[a] - Am[a]) * log(1 - p));
			else if (e->fam == 1) pl += scale * (Am[a] * log(p) - N[a] * p);
			else if (g->bvar) pl += scale * (-(S2[a] - 2 * p * Am[a] + p * p * N[a]) / (2 * f->s2b[m][a]) - 0.5 * N[a] * log(2 * M_PI * f->s2b[m][a]));
			else pl += scale * (-(S2[a] - 2 * p * Am[a] + p * p * N[a]) / (2 * f->s2[m]) - 0.5 * N[a] * log(2 * M_PI * f->s2[m]));
		}
		free(Am); free(N); free(S2);
	}
	free(U); free(Vv); free(W);
	return pl;
}

/* one sweep of the E step over all groups; returns the largest change of a membership probability */
static double mp_estep(const Pm *g, PFit *f) {
	int k, m, s, a, l, i, nmax = 0, qmax = 0;
	double mx = 0, *U, *Vv, *W, *Z;
	for (k = 0; k < g->K; k++) { if (g->n[k] > nmax) nmax = g->n[k]; if (f->Q[k] > qmax) qmax = f->Q[k]; }
	U = malloc(sizeof(double) * (size_t)nmax * qmax); Vv = malloc(sizeof(double) * (size_t)nmax * qmax); W = malloc(sizeof(double) * (size_t)nmax * qmax); Z = malloc(sizeof(double) * (size_t)nmax * qmax);
	for (k = 0; k < g->K; k++) {
		int Q = f->Q[k], n = g->n[k];
		for (i = 0; i < n; i++) for (a = 0; a < Q; a++) Z[(size_t)i * Q + a] = log(f->alpha[k][a] > 1e-300 ? f->alpha[k][a] : 1e-300);
		for (m = 0; m < g->M; m++) {
			const PNet *e = &g->net[m];
			int QB = f->Q[e->B - 1];
			for (s = 0; s < 2; s++) {
				int grp = s ? e->B : e->A, oth = s ? e->A : e->B, Qo = f->Q[oth - 1];
				const double *D, *Md, *Y2d;
				if (grp != k + 1) continue;
				if (s == 1 && e->one && !e->dir) continue;
				D = s ? e->Yt : e->Y; Md = s ? e->Mt : e->M; Y2d = s ? e->Y2t : e->Y2;
				dmm(D, n, g->n[oth - 1], f->tau[oth - 1], Qo, U); dmm(Md, n, g->n[oth - 1], f->tau[oth - 1], Qo, Vv);
				if (e->fam == 2) dmm(Y2d, n, g->n[oth - 1], f->tau[oth - 1], Qo, W);
				for (i = 0; i < n; i++) for (a = 0; a < Q; a++) {
					double sum = 0;
					for (l = 0; l < Qo; l++) {
						int ix = s ? l * QB + a : a * QB + l;
						double u = U[(size_t)i * Qo + l], v = Vv[(size_t)i * Qo + l], p = f->pi[m][ix];
						if (e->fam == 0) sum += u * log(p) + (v - u) * log(1 - p);
						else if (e->fam == 1) sum += u * log(p) - v * p;
						else {
							double s2c = g->bvar ? f->s2b[m][ix] : f->s2[m];
							sum += -(W[(size_t)i * Qo + l] - 2 * p * u + p * p * v) / (2 * s2c) - 0.5 * v * log(2 * M_PI * s2c);
						}
					}
					Z[(size_t)i * Q + a] += sum;
				}
			}
		}
		for (i = 0; i < n; i++) {
			double mm = -1e300, sum = 0;
			for (a = 0; a < Q; a++) if (Z[(size_t)i * Q + a] > mm) mm = Z[(size_t)i * Q + a];
			for (a = 0; a < Q; a++) { Z[(size_t)i * Q + a] = exp(Z[(size_t)i * Q + a] - mm); sum += Z[(size_t)i * Q + a]; }
			for (a = 0; a < Q; a++) {
				double t = Z[(size_t)i * Q + a] / sum, d;
				if (t < 1e-10) t = 1e-10;
				d = fabs(t - f->tau[k][(size_t)i * Q + a]); if (d > mx) mx = d;
				f->tau[k][(size_t)i * Q + a] = t;
			}
		}
	}
	free(U); free(Vv); free(W); free(Z);
	return mx;
}

static void mp_vem(const Pm *g, PFit *f) {
	int it, sw, k, m, i, a;
	double jold = -1e300, pl = 0, h = 0, pen = 0;
	for (it = 0; it < 300; it++) {
		pl = mp_mstep(g, f);
		for (sw = 0; sw < 10; sw++) if (mp_estep(g, f) < 1e-3) break;
		pl = mp_mstep(g, f);
		h = 0;
		for (k = 0; k < g->K; k++) for (i = 0; i < g->n[k]; i++) for (a = 0; a < f->Q[k]; a++) { double t = f->tau[k][(size_t)i * f->Q[k] + a]; h -= t * log(t > 1e-300 ? t : 1e-300); }
		if (fabs(pl + h - jold) < 1e-7 * (1 + fabs(pl + h))) { jold = pl + h; break; }
		jold = pl + h;
	}
	f->PL = pl; f->H = h; f->J = pl + h; f->npar = 0;
	for (m = 0; m < g->M; m++) {
		const PNet *e = &g->net[m];
		double QA = f->Q[e->A - 1], QB = f->Q[e->B - 1];
		double cells = e->one ? (e->dir ? QA * QA : QA * (QA + 1) / 2) : QA * QB;
		double np = cells * ((e->fam == 2 && g->bvar) ? 2 : 1) + ((e->fam == 2 && !g->bvar) ? 1 : 0);
		f->npar += np; pen += np * log(e->ndata);
	}
	for (k = 0; k < g->K; k++) { pen += (f->Q[k] - 1) * log((double)g->n[k]); f->npar += f->Q[k] - 1; }
	f->icl = pl - 0.5 * pen;
}

/* features of the actors of group k: the rows (and columns) of the data of the networks they appear in, standardised */
static int mp_features(const Pm *g, int k, double **Vout) {
	int n = g->n[k], dim = 0, m, s, i, j, c = 0;
	double *V;
	for (m = 0; m < g->M; m++) for (s = 0; s < 2; s++) {
		const PNet *e = &g->net[m];
		int grp = s ? e->B : e->A;
		if (grp != k + 1 || (s == 1 && e->one && !e->dir)) continue;
		dim += s ? e->nA : e->nB;
	}
	if (dim == 0) { *Vout = NULL; return 0; }
	V = calloc((size_t)n * dim, sizeof(double));
	for (m = 0; m < g->M; m++) for (s = 0; s < 2; s++) {
		const PNet *e = &g->net[m];
		int grp = s ? e->B : e->A, no = s ? e->nA : e->nB;
		const double *D, *Md;
		double sm = 0, s2 = 0, cnt = 0, mu, sd;
		if (grp != k + 1 || (s == 1 && e->one && !e->dir)) continue;
		D = s ? e->Yt : e->Y; Md = s ? e->Mt : e->M;
		for (i = 0; i < n; i++) for (j = 0; j < no; j++) if (Md[(size_t)i * no + j] > 0) { double y = D[(size_t)i * no + j]; sm += y; s2 += y * y; cnt++; }
		mu = cnt > 0 ? sm / cnt : 0; sd = cnt > 1 ? sqrt(fmax(s2 / cnt - mu * mu, 1e-12)) : 1;
		for (i = 0; i < n; i++) for (j = 0; j < no; j++) V[(size_t)i * dim + c + j] = Md[(size_t)i * no + j] > 0 ? (D[(size_t)i * no + j] - mu) / sd : 0;
		c += no;
	}
	*Vout = V;
	return dim;
}

static int run_mp(const Pm *g, const int *Qmin, const int *Qmax, int restarts, Rng *rng, double *out, long *offp, long ncell) {
	int K = g->K, k, m, r, i, a, cell;
	double **F = calloc(K, sizeof(double *)); int *dim = calloc(K, sizeof(int));
	int *stride = calloc(K, sizeof(int)), *Q = calloc(K, sizeof(int));
	PFit *fits = calloc(ncell, sizeof(PFit)); int *have = calloc(ncell, sizeof(int));
	long off = *offp;
	for (k = 0; k < K; k++) dim[k] = mp_features(g, k, &F[k]);
	stride[K - 1] = 1;
	for (k = K - 2; k >= 0; k--) stride[k] = stride[k + 1] * (Qmax[k + 1] - Qmin[k + 1] + 1);
	for (cell = 0; cell < ncell; cell++) {
		int c = cell, ns, npred = 0, r2;
		int **lab = calloc(K, sizeof(int *)); PFit best; int hb = 0;
		for (k = 0; k < K; k++) { int d = c / stride[k]; c -= d * stride[k]; Q[k] = Qmin[k] + d; lab[k] = malloc(sizeof(int) * g->n[k]); }
		for (k = 0; k < K; k++) if (Q[k] > Qmin[k] && have[cell - stride[k]]) npred += Q[k] - 1;
		ns = restarts + 1 + npred;
		r2 = 0;
		for (r = 0; r < ns; r++) {
			PFit f; int psrc = -1, blk = -1;
			if (r > restarts) {   /* split start: block blk of group psrc of the cell with one block fewer in that group */
				int t = r - restarts - 1;
				for (k = 0; k < K && psrc < 0; k++) if (Q[k] > Qmin[k] && have[cell - stride[k]]) { if (t < Q[k] - 1) { psrc = k; blk = t; } else t -= Q[k] - 1; }
			}
			pfit_alloc(g, &f, Q);
			for (k = 0; k < K; k++) {
				if (dim[k] == 0 || Q[k] == 1) { for (i = 0; i < g->n[k]; i++) lab[k][i] = 0; }
				else if (psrc < 0) kmeans(F[k], dim[k], dim[k], NULL, g->n[k], Q[k], r == 0 ? 0 : 1, lab[k], rng);
			}
			if (psrc >= 0) {
				const PFit *pf = &fits[cell - stride[psrc]];
				for (k = 0; k < K; k++) {
					int *hard = malloc(sizeof(int) * g->n[k]);
					hard_labels(pf->tau[k], g->n[k], pf->Q[k], hard);
					for (i = 0; i < g->n[k]; i++) lab[k][i] = hard[i];
					if (k == psrc) {
						int *idx = malloc(sizeof(int) * g->n[k]), *l2 = malloc(sizeof(int) * g->n[k]), mm = 0;
						for (i = 0; i < g->n[k]; i++) if (hard[i] == blk) idx[mm++] = i;
						if (mm >= 2 && dim[k] > 0) { kmeans(F[k], dim[k], dim[k], idx, mm, 2, 1, l2, rng); for (i = 0; i < mm; i++) if (l2[i] == 1) lab[k][idx[i]] = Q[k] - 1; }
						free(idx); free(l2);
					}
					free(hard);
				}
			}
			for (k = 0; k < K; k++) for (i = 0; i < g->n[k]; i++) for (a = 0; a < Q[k]; a++) f.tau[k][(size_t)i * Q[k] + a] = (lab[k][i] == a) ? 0.95 + 0.05 / Q[k] : 0.05 / Q[k];
			mp_vem(g, &f);
			if (!hb || f.icl > best.icl) { if (hb) pfit_free(g, &best); best = f; hb = 1; } else pfit_free(g, &f);
		}
		(void)r2;
		fits[cell] = best; have[cell] = 1;
		for (k = 0; k < K; k++) free(lab[k]);
		free(lab);
	}
	for (cell = 0; cell < ncell; cell++) {
		const PFit *b = &fits[cell];
		out[off++] = b->icl; out[off++] = b->J; out[off++] = b->PL; out[off++] = b->H; out[off++] = b->npar;
		for (k = 0; k < K; k++) out[off++] = b->Q[k];
		for (k = 0; k < K; k++) for (i = 0; i < g->n[k] * b->Q[k]; i++) out[off++] = b->tau[k][i];
		for (m = 0; m < g->M; m++) {
			int cc = b->Q[g->net[m].A - 1] * b->Q[g->net[m].B - 1];
			for (i = 0; i < cc; i++) out[off++] = b->pi[m][i];
			if (g->bvar) for (i = 0; i < cc; i++) out[off++] = b->s2b[m] ? b->s2b[m][i] : 1.0;
			out[off++] = b->s2[m];
		}
		for (k = 0; k < K; k++) for (a = 0; a < b->Q[k]; a++) out[off++] = b->alpha[k][a];
		pfit_free(g, &fits[cell]);
	}
	for (k = 0; k < K; k++) free(F[k]);
	free(F); free(dim); free(stride); free(Q); free(fits); free(have);
	*offp = off;
	return 0;
}

static int mp_entry(void) {
	ST_double v; int K, M, restarts, flags, k, m; unsigned long long seed; long i, j, p, hdr, tot = 0, ncell = 1; Pm g; Rng rng;
	int *Qmin, *Qmax; double *out; long off = 0;
	SF_vdata(1, 1, &v); if (v != SBM_PROTOCOL) { SF_error("sbm_vem: protocol mismatch\n"); return 198; }
	SF_vdata(1, 2, &v); K = (int)v; SF_vdata(1, 3, &v); M = (int)v; SF_vdata(1, 4, &v); seed = (unsigned long long)v; SF_vdata(1, 5, &v); restarts = (int)v;
	SF_vdata(1, 6, &v); flags = (int)v;
	if (K < 1 || K > 8 || M < 1 || M > 50) { SF_error("sbm_vem: invalid multipartite block\n"); return 198; }
	memset(&g, 0, sizeof(g)); g.K = K; g.M = M; g.loops = flags & 1; g.bvar = (flags >> 1) & 1;
	g.n = calloc(K, sizeof(int)); Qmin = calloc(K, sizeof(int)); Qmax = calloc(K, sizeof(int)); g.net = calloc(M, sizeof(PNet));
	for (k = 0; k < K; k++) {
		SF_vdata(1, (ST_int)(8 + k), &v); g.n[k] = (int)v;
		SF_vdata(1, (ST_int)(8 + K + k), &v); Qmin[k] = (int)v;
		SF_vdata(1, (ST_int)(8 + 2 * K + k), &v); Qmax[k] = (int)v;
		if (g.n[k] < 2 || Qmin[k] < 1 || Qmax[k] < Qmin[k] || Qmax[k] > g.n[k]) { SF_error("sbm_vem: invalid multipartite block\n"); return 198; }
		ncell *= (Qmax[k] - Qmin[k] + 1);
	}
	if (ncell > 4000) { SF_error("sbm_vem: too many combinations of numbers of blocks\n"); return 198; }
	hdr = 7 + 3 * K + 4 * M;
	{
		long dpos = hdr;
		for (m = 0; m < M; m++) {
			PNet *e = &g.net[m]; long NN; long obsc = 0;
			SF_vdata(1, (ST_int)(8 + 3 * K + 4 * m), &v); e->A = (int)v;
			SF_vdata(1, (ST_int)(9 + 3 * K + 4 * m), &v); e->B = (int)v;
			SF_vdata(1, (ST_int)(10 + 3 * K + 4 * m), &v); e->dir = (int)v;
			SF_vdata(1, (ST_int)(11 + 3 * K + 4 * m), &v); e->fam = (int)v;
			if (e->A < 1 || e->A > K || e->B < 1 || e->B > K || e->fam < 0 || e->fam > 2) { SF_error("sbm_vem: invalid network description\n"); return 198; }
			e->one = (e->A == e->B); e->nA = g.n[e->A - 1]; e->nB = g.n[e->B - 1]; if (!e->one) e->dir = 1;
			NN = (long)e->nA * e->nB;
			e->Y = calloc(NN, sizeof(double)); e->M = calloc(NN, sizeof(double)); e->Y2 = e->fam == 2 ? calloc(NN, sizeof(double)) : NULL;
			for (i = 0; i < e->nA; i++) for (j = 0; j < e->nB; j++) {
				if (e->one && i == j && !g.loops) continue;
				p = dpos + i * e->nB + j + 1;
				SF_vdata(1, (ST_int)p, &v);
				if (SF_is_missing(v)) continue;
				{ double x = e->fam == 0 ? (v > 0 ? 1.0 : 0.0) : (double)v;
				  e->Y[i * e->nB + j] = x; e->M[i * e->nB + j] = 1; if (e->Y2) e->Y2[i * e->nB + j] = x * x; obsc++; }
			}
			dpos += NN;
			e->ndata = (e->one && !e->dir) ? ((double)obsc - (g.loops ? e->nA : 0)) / 2 + (g.loops ? e->nA : 0) : (double)obsc;
			if (e->ndata < 2) e->ndata = 2;
			if (!e->one || e->dir) {
				e->Yt = calloc(NN, sizeof(double)); e->Mt = calloc(NN, sizeof(double));
				for (i = 0; i < e->nA; i++) for (j = 0; j < e->nB; j++) { e->Yt[j * e->nA + i] = e->Y[i * e->nB + j]; e->Mt[j * e->nA + i] = e->M[i * e->nB + j]; }
				if (e->Y2) { e->Y2t = calloc(NN, sizeof(double)); for (i = 0; i < e->nA; i++) for (j = 0; j < e->nB; j++) e->Y2t[j * e->nA + i] = e->Y2[i * e->nB + j]; }
			}
		}
	}
	{
		long cells = 1;
		for (k = 0; k < K; k++) cells *= 1;
		(void)cells;
		/* upper bound of the output: every cell of the grid at the largest numbers of blocks */
		{
			long perq = 5 + K;
			for (k = 0; k < K; k++) perq += (long)g.n[k] * Qmax[k] + Qmax[k];
			for (m = 0; m < M; m++) perq += (long)Qmax[g.net[m].A - 1] * Qmax[g.net[m].B - 1] * (1 + (g.bvar ? 1 : 0)) + 1;
			tot = perq * ncell;
		}
	}
	out = malloc(sizeof(double) * tot); rng_seed(&rng, seed);
	{ int rc = run_mp(&g, Qmin, Qmax, restarts, &rng, out, &off, ncell); if (rc) return rc; }
	for (i = 0; i < off; i++) SF_vstore(2, (ST_int)(i + 1), (ST_double)out[i]);
	free(out);
	return 0;
}
