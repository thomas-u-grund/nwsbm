/* ====================================================================================================================
   Multiplex stochastic block model (code 20): L layers (networks on the same actors), one set of blocks shared by all layers, one block
   parameter matrix (and, for the Gaussian family, one variance) per layer, the layers independent given the blocks (R sbm estimateMultiplexSBM
   with dependent = FALSE). Each layer has its own family (0 Bernoulli, 1 Poisson, 2 Gaussian). Variational EM as in the one-layer model;
   dense data (n x n per layer). ICL = PL - 1/2 [ sum_l npar_l log(ndata_l) + (Q - 1) log n ] (the sbm definition).
   Input (column v1): protocol, n, directed, L, Qmin, Qmax, seed, restarts, model_1..model_L, then the layers (layer-major, row-major n x n,
   missing = Stata missing). Output (column v2): per Q: ICL, J, PL, H, npar, Q, tau (n x Q), per layer: pi (Q x Q), sigma2; then alpha (Q).
   ==================================================================================================================== */
typedef struct {
	int n, L, directed, loops;
	int bvar, cvar, bclamp;                       /* bvar: block-specific Gaussian variances (as sbm/GREMLINS); cvar: one variance for all layers (blockmodels homoscedastic) */
	int *model;
	double **Y, **Yt, **Y2, **Y2t, **M, **Mt;   /* data (0 where missing or diagonal), transposed copies (directed only), squares (Gaussian), observed masks */
	double *cst, *ndata;                  /* per layer: constant of the log likelihood (-sum log y! for Poisson), observed pairs */
} Mx;

typedef struct { int Q; double *tau, *alpha, **pi, *s2, **s2b; double PL, H, J, icl, npar; } MFit;

static void mfit_alloc(const Mx *g, MFit *f, int Q) {
	int l;
	f->Q = Q; f->tau = calloc((size_t)g->n * Q, sizeof(double)); f->alpha = calloc(Q, sizeof(double));
	f->pi = calloc(g->L, sizeof(double *)); f->s2 = calloc(g->L, sizeof(double)); f->s2b = calloc(g->L, sizeof(double *));
	for (l = 0; l < g->L; l++) { f->pi[l] = calloc((size_t)Q * Q, sizeof(double)); f->s2b[l] = g->bvar ? calloc((size_t)Q * Q, sizeof(double)) : NULL; }
}
static void mfit_free(const Mx *g, MFit *f) {
	int l;
	for (l = 0; l < g->L; l++) { free(f->pi[l]); free(f->s2b[l]); }
	free(f->tau); free(f->alpha); free(f->pi); free(f->s2); free(f->s2b); memset(f, 0, sizeof(*f));
}

/* out (n x Q) = D (n x n, row major) * T (n x Q) */
static void dmm_n(const double *D, int n, const double *T, int Q, double *out) {
	int i, j, q;
	memset(out, 0, sizeof(double) * (size_t)n * Q);
	for (i = 0; i < n; i++) {
		double *o = out + (size_t)i * Q;
		for (j = 0; j < n; j++) {
			double d = D[(size_t)i * n + j];
			if (d != 0) { const double *t = T + (size_t)j * Q; for (q = 0; q < Q; q++) o[q] += d * t[q]; }
		}
	}
}

static double mclamp(double p, int model) { if (model == 2) return p; if (model == 0) return p < 1e-9 ? 1e-9 : (p > 1 - 1e-9 ? 1 - 1e-9 : p); return p < 1e-9 ? 1e-9 : p; }

/* M step and the complete-data quantities of every layer; returns PL */
static double multi_mstep(const Mx *g, MFit *f, double *U, double *Vv, double *tmp) {
	int n = g->n, Q = f->Q, l, a, b, i;
	double pl = 0, rsst = 0, nobst = 0;
	double *rssl = calloc(g->L, sizeof(double)), *nobsl = calloc(g->L, sizeof(double));
	for (a = 0; a < Q; a++) { double s = 0; for (i = 0; i < n; i++) s += f->tau[(size_t)i * Q + a]; f->alpha[a] = s / n; }
	for (i = 0; i < n; i++) for (a = 0; a < Q; a++) { double t = f->tau[(size_t)i * Q + a]; pl += t * log(t > 1e-300 ? f->alpha[a] : 1.0); }
	for (l = 0; l < g->L; l++) {
		double *A = calloc((size_t)Q * Q, sizeof(double)), *N = calloc((size_t)Q * Q, sizeof(double)), *S2 = calloc((size_t)Q * Q, sizeof(double));
		double scale = g->directed ? 1.0 : 0.5, totN = 0, rss = 0;
		dmm_n(g->Y[l], n, f->tau, Q, U);
		for (a = 0; a < Q; a++) for (b = 0; b < Q; b++) { double s = 0; for (i = 0; i < n; i++) s += f->tau[(size_t)i * Q + a] * U[(size_t)i * Q + b]; A[a * Q + b] = s; }
		dmm_n(g->M[l], n, f->tau, Q, Vv);
		for (a = 0; a < Q; a++) for (b = 0; b < Q; b++) { double s = 0; for (i = 0; i < n; i++) s += f->tau[(size_t)i * Q + a] * Vv[(size_t)i * Q + b]; N[a * Q + b] = s; totN += s; }
		if (g->model[l] == 2) {
			dmm_n(g->Y2[l], n, f->tau, Q, tmp);
			for (a = 0; a < Q; a++) for (b = 0; b < Q; b++) { double s = 0; for (i = 0; i < n; i++) s += f->tau[(size_t)i * Q + a] * tmp[(size_t)i * Q + b]; S2[a * Q + b] = s; }
		}
		for (a = 0; a < Q; a++) for (b = 0; b < Q; b++) f->pi[l][a * Q + b] = mclamp(N[a * Q + b] > 1e-12 ? A[a * Q + b] / N[a * Q + b] : 0.0, g->model[l]);
		if (g->model[l] == 2) {
			for (a = 0; a < Q * Q; a++) rss += S2[a] - 2 * f->pi[l][a] * A[a] + f->pi[l][a] * f->pi[l][a] * N[a];
			f->s2[l] = totN > 0 ? rss / totN : 1.0; if (f->s2[l] < 1e-8) f->s2[l] = 1e-8;
			rssl[l] = rss; nobsl[l] = totN; rsst += rss; nobst += totN;
			if (g->bvar) for (a = 0; a < Q * Q; a++) {
				double r = S2[a] - 2 * f->pi[l][a] * A[a] + f->pi[l][a] * f->pi[l][a] * N[a];
				f->s2b[l][a] = N[a] > 1e-12 ? r / N[a] : 1.0; if (f->s2b[l][a] < 1e-8) f->s2b[l][a] = 1e-8;
			}
		}
		for (a = 0; a < Q * Q; a++) {
			double p = f->pi[l][a];
			if (g->model[l] == 0) pl += scale * (A[a] * log(p) + (N[a] - A[a]) * log(1 - p));
			else if (g->model[l] == 1) pl += scale * (A[a] * log(p) - N[a] * p);
			else if (g->bvar) pl += scale * (-(S2[a] - 2 * p * A[a] + p * p * N[a]) / (2 * f->s2b[l][a]) - 0.5 * N[a] * log(2 * M_PI * f->s2b[l][a]));
			else if (!g->cvar) pl += scale * (-(S2[a] - 2 * p * A[a] + p * p * N[a]) / (2 * f->s2[l]) - 0.5 * N[a] * log(2 * M_PI * f->s2[l]));
		}
		pl += scale * g->cst[l];
		free(A); free(N); free(S2);
	}
	if (g->cvar) {   /* one variance for all Gaussian layers: pooled residual sum of squares (blockmodels gaussian_multivariate_independent_homoscedastic) */
		double sp = nobst > 0 ? rsst / nobst : 1.0, scale = g->directed ? 1.0 : 0.5;
		if (sp < 1e-8) sp = 1e-8;
		for (l = 0; l < g->L; l++) if (g->model[l] == 2) { f->s2[l] = sp; pl += scale * (-rssl[l] / (2 * sp) - 0.5 * nobsl[l] * log(2 * M_PI * sp)); }
	}
	free(rssl); free(nobsl);
	return pl;
}

/* one sweep of the fixed-point E step; returns the largest change of tau */
static double multi_estep(const Mx *g, MFit *f, double *U, double *Vv, double *W, double *Z) {
	int n = g->n, Q = f->Q, l, a, k, i, pass, npass = g->directed ? 2 : 1;
	double mx = 0;
	for (i = 0; i < n; i++) for (a = 0; a < Q; a++) Z[(size_t)i * Q + a] = log(f->alpha[a] > 1e-300 ? f->alpha[a] : 1e-300);
	for (l = 0; l < g->L; l++) {
		double s2 = f->s2[l];
		for (pass = 0; pass < npass; pass++) {
			const double *Yd = pass ? g->Yt[l] : g->Y[l], *Md = pass ? g->Mt[l] : g->M[l];
			dmm_n(Yd, n, f->tau, Q, U); dmm_n(Md, n, f->tau, Q, Vv);
			if (g->model[l] == 2) { dmm_n(pass ? g->Y2t[l] : g->Y2[l], n, f->tau, Q, W); }
			for (i = 0; i < n; i++) for (a = 0; a < Q; a++) {
				double s = 0;
				for (k = 0; k < Q; k++) {
					double u = U[(size_t)i * Q + k], v = Vv[(size_t)i * Q + k], p = pass ? f->pi[l][k * Q + a] : f->pi[l][a * Q + k];
					if (g->model[l] == 0) s += u * log(p) + (v - u) * log(1 - p);
					else if (g->model[l] == 1) s += u * log(p) - v * p;
					else {
						double s2c = g->bvar ? f->s2b[l][pass ? k * Q + a : a * Q + k] : s2;
						s += -(W[(size_t)i * Q + k] - 2 * p * u + p * p * v) / (2 * s2c) - 0.5 * v * log(2 * M_PI * s2c);
					}
				}
				Z[(size_t)i * Q + a] += s;
			}
		}
	}
	for (i = 0; i < n; i++) {
		double m = -1e300, sum = 0;
		for (a = 0; a < Q; a++) if (Z[(size_t)i * Q + a] > m) m = Z[(size_t)i * Q + a];
		for (a = 0; a < Q; a++) { Z[(size_t)i * Q + a] = exp(Z[(size_t)i * Q + a] - m); sum += Z[(size_t)i * Q + a]; }
		if (g->bclamp) {   /* blockmodels: memberships clamped into [0.1/n, 1 - 0.1/n] and renormalised */
			double tol = 0.1 / n, s = 0;
			for (a = 0; a < Q; a++) { double t = Z[(size_t)i * Q + a] / sum; if (t < tol) t = tol; else if (t > 1 - tol) t = 1 - tol; Z[(size_t)i * Q + a] = t; s += t; }
			for (a = 0; a < Q; a++) { double t = Z[(size_t)i * Q + a] / s, d = fabs(t - f->tau[(size_t)i * Q + a]); if (d > mx) mx = d; f->tau[(size_t)i * Q + a] = t; }
			continue;
		}
		for (a = 0; a < Q; a++) {
			double t = Z[(size_t)i * Q + a] / sum, d;
			if (t < 1e-10) t = 1e-10;
			d = fabs(t - f->tau[(size_t)i * Q + a]); if (d > mx) mx = d;
			f->tau[(size_t)i * Q + a] = t;
		}
	}
	return mx;
}

static void multi_vem(const Mx *g, MFit *f) {
	int n = g->n, Q = f->Q, it, sw, l, i, a;
	double *U = malloc(sizeof(double) * (size_t)n * Q), *Vv = malloc(sizeof(double) * (size_t)n * Q), *W = malloc(sizeof(double) * (size_t)n * Q), *Z = malloc(sizeof(double) * (size_t)n * Q);
	double jold = -1e300, pl = 0, h = 0, pen = 0;
	for (it = 0; it < 300; it++) {
		pl = multi_mstep(g, f, U, Vv, W);
		for (sw = 0; sw < 10; sw++) if (multi_estep(g, f, U, Vv, W, Z) < 1e-3) break;
		pl = multi_mstep(g, f, U, Vv, W);
		h = 0;
		for (i = 0; i < n; i++) for (a = 0; a < Q; a++) { double t = f->tau[(size_t)i * Q + a]; h -= t * log(t > 1e-300 ? t : 1e-300); }
		if (fabs(pl + h - jold) < 1e-7 * (1 + fabs(pl + h))) { jold = pl + h; break; }
		jold = pl + h;
	}
	f->PL = pl; f->H = h; f->J = pl + h;
	f->npar = 0;
	if (g->cvar) {   /* blockmodels: every parameter counted with the log of the total number of observations */
		double nd = 0;
		for (l = 0; l < g->L; l++) { f->npar += g->directed ? (double)Q * Q : (double)Q * (Q + 1) / 2; nd += g->ndata[l]; }
		f->npar += 1; pen = f->npar * log(nd);
	}
	else for (l = 0; l < g->L; l++) {
		double cells = g->directed ? (double)Q * Q : (double)Q * (Q + 1) / 2;
		double np = cells * ((g->model[l] == 2 && g->bvar) ? 2 : 1) + ((g->model[l] == 2 && !g->bvar) ? 1 : 0);
		f->npar += np; pen += np * log(g->ndata[l]);
	}
	f->icl = pl - 0.5 * (pen + (Q - 1) * log((double)n));
	f->npar += Q - 1;
	free(U); free(Vv); free(W); free(Z);
}

static void multi_features(const Mx *g, double *V, int dim) {
	int n = g->n, l, i, j, c = 0;
	for (l = 0; l < g->L; l++) {
		double s = 0, s2 = 0, cnt = 0, mu, sd;
		for (i = 0; i < n; i++) for (j = 0; j < n; j++) if (i != j && g->M[l][(size_t)i * n + j] > 0) { double y = g->Y[l][(size_t)i * n + j]; s += y; s2 += y * y; cnt++; }
		mu = cnt > 0 ? s / cnt : 0; sd = cnt > 1 ? sqrt(fmax(s2 / cnt - mu * mu, 1e-12)) : 1;
		for (i = 0; i < n; i++) {
			for (j = 0; j < n; j++) V[(size_t)i * dim + c + j] = (i != j && g->M[l][(size_t)i * n + j] > 0) ? (g->Y[l][(size_t)i * n + j] - mu) / sd : 0;
			if (g->directed) for (j = 0; j < n; j++) V[(size_t)i * dim + c + n + j] = (i != j && g->M[l][(size_t)j * n + i] > 0) ? (g->Y[l][(size_t)j * n + i] - mu) / sd : 0;
		}
		c += n * (g->directed ? 2 : 1);
	}
}

static int run_multi(const Mx *g, int Qmin, int Qmax, int restarts, Rng *rng, double *out, long *offp) {
	int n = g->n, dim = g->L * g->n * (g->directed ? 2 : 1), Q, r, i, a, l;
	double *V = malloc(sizeof(double) * (size_t)n * dim);
	MFit prev; int have_prev = 0;
	long off = *offp;
	if (!V) return 909;
	multi_features(g, V, dim);
	for (Q = Qmin; Q <= Qmax; Q++) {
		MFit best; int have = 0; int *lab = malloc(sizeof(int) * n);
		int ns = restarts + 1 + (have_prev ? Q - 1 : 0);
		for (r = 0; r < ns; r++) {
			MFit f; mfit_alloc(g, &f, Q);
			if (r == 0) kmeans(V, dim, dim, NULL, n, Q, 0, lab, rng);
			else if (r <= restarts) kmeans(V, dim, dim, NULL, n, Q, 1, lab, rng);
			else {
				int b = r - restarts - 1, *hard = malloc(sizeof(int) * n), *idx = malloc(sizeof(int) * n), *l2 = malloc(sizeof(int) * n), m = 0;
				hard_labels(prev.tau, n, prev.Q, hard);
				for (i = 0; i < n; i++) { lab[i] = hard[i]; if (hard[i] == b) idx[m++] = i; }
				if (m >= 2) { kmeans(V, dim, dim, idx, m, 2, 1, l2, rng); for (i = 0; i < m; i++) if (l2[i] == 1) lab[idx[i]] = Q - 1; }
				free(hard); free(idx); free(l2);
			}
			for (i = 0; i < n; i++) for (a = 0; a < Q; a++) f.tau[(size_t)i * Q + a] = (lab[i] == a) ? 0.95 + 0.05 / Q : 0.05 / Q;
			multi_vem(g, &f);
			if (!have || f.icl > best.icl) { if (have) mfit_free(g, &best); best = f; have = 1; } else mfit_free(g, &f);
		}
		free(lab);
		out[off++] = best.icl; out[off++] = best.J; out[off++] = best.PL; out[off++] = best.H; out[off++] = best.npar; out[off++] = Q;
		for (i = 0; i < n * Q; i++) out[off++] = best.tau[i];
		for (l = 0; l < g->L; l++) {
			for (i = 0; i < Q * Q; i++) out[off++] = best.pi[l][i];
			if (g->bvar) for (i = 0; i < Q * Q; i++) out[off++] = best.s2b[l] ? best.s2b[l][i] : 1.0;
			out[off++] = best.s2[l];
		}
		for (a = 0; a < Q; a++) out[off++] = best.alpha[a];
		if (have_prev) mfit_free(g, &prev);
		prev = best; have_prev = 1;
	}
	if (have_prev) mfit_free(g, &prev);
	free(V);
	*offp = off;
	return 0;
}

static int multi_entry(void) {
	ST_double v; int n, directed, L, Qmin, Qmax, restarts, l, loops; unsigned long long seed; long i, j, p, hdr, NN; Mx g; Rng rng; double *out; long off = 0, tot;
	SF_vdata(1, 1, &v); if (v != SBM_PROTOCOL) { SF_error("sbm_vem: protocol mismatch\n"); return 198; }
	SF_vdata(1, 2, &v); n = (int)v; SF_vdata(1, 3, &v); directed = (int)v; SF_vdata(1, 4, &v); L = (int)v;
	SF_vdata(1, 5, &v); Qmin = (int)v; SF_vdata(1, 6, &v); Qmax = (int)v; SF_vdata(1, 7, &v); seed = (unsigned long long)v; SF_vdata(1, 8, &v); restarts = (int)v;
	if (n < 3 || L < 1 || L > 50 || Qmin < 1 || Qmax < Qmin || Qmax > n) { SF_error("sbm_vem: invalid multiplex block\n"); return 198; }
	SF_vdata(1, 9, &v); loops = (int)v & 1;
	hdr = 9 + L; NN = (long)n * n;
	memset(&g, 0, sizeof(g)); g.n = n; g.L = L; g.directed = directed; g.loops = loops; g.bvar = ((int)v >> 1) & 1; g.cvar = ((int)v >> 2) & 1; g.bclamp = g.cvar;
	g.model = calloc(L, sizeof(int)); g.Y = calloc(L, sizeof(double *)); g.Yt = calloc(L, sizeof(double *)); g.Y2 = calloc(L, sizeof(double *)); g.Y2t = calloc(L, sizeof(double *)); g.M = calloc(L, sizeof(double *)); g.Mt = calloc(L, sizeof(double *));
	g.cst = calloc(L, sizeof(double)); g.ndata = calloc(L, sizeof(double));
	for (l = 0; l < L; l++) {
		long obsc = 0;
		SF_vdata(1, (ST_int)(10 + l), &v); g.model[l] = (int)v;
		if (g.model[l] < 0 || g.model[l] > 2) { SF_error("sbm_vem: invalid family\n"); return 198; }
		g.Y[l] = calloc(NN, sizeof(double)); g.M[l] = calloc(NN, sizeof(double)); g.Y2[l] = g.model[l] == 2 ? calloc(NN, sizeof(double)) : NULL;
		for (i = 0; i < n; i++) for (j = 0; j < n; j++) {
			if (i == j && !loops) continue;
			p = hdr + (long)l * NN + i * n + j + 1;
			SF_vdata(1, (ST_int)p, &v);
			if (SF_is_missing(v)) continue;
			{ double x = g.model[l] == 0 ? (v > 0 ? 1.0 : 0.0) : (double)v;
			  g.Y[l][i * n + j] = x; g.M[l][i * n + j] = 1; if (g.Y2[l]) g.Y2[l][i * n + j] = x * x; obsc++; }
		}
		g.ndata[l] = directed ? (double)obsc : ((double)obsc - (loops ? n : 0)) / 2 + (loops ? n : 0); if (g.ndata[l] < 2) g.ndata[l] = 2;
		if (!directed) g.cst[l] = g.cst[l]; /* the constant is over ordered cells; the likelihood is halved by the scale of PL */
		if (directed) {
			g.Yt[l] = calloc(NN, sizeof(double)); g.Mt[l] = calloc(NN, sizeof(double));
			for (i = 0; i < n; i++) for (j = 0; j < n; j++) { g.Yt[l][i * n + j] = g.Y[l][j * n + i]; g.Mt[l][i * n + j] = g.M[l][j * n + i]; }
			if (g.Y2[l]) { g.Y2t[l] = calloc(NN, sizeof(double)); for (i = 0; i < n; i++) for (j = 0; j < n; j++) g.Y2t[l][i * n + j] = g.Y2[l][j * n + i]; }
		}
	}
	tot = 0; for (i = Qmin; i <= Qmax; i++) tot += 6 + (long)n * i + (long)L * (i * i + (g.bvar ? i * i : 0) + 1) + i;
	out = malloc(sizeof(double) * tot); rng_seed(&rng, seed);
	{ int rc = run_multi(&g, Qmin, Qmax, restarts, &rng, out, &off); if (rc) return rc; }
	for (i = 0; i < off; i++) SF_vstore(2, (ST_int)(i + 1), (ST_double)out[i]);
	free(out);
	return 0;
}

