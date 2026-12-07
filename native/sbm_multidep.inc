/* ====================================================================================================================
   Dependent multiplex stochastic block model (code 22): L layers on the same actors with shared blocks, the layers NOT independent given the blocks
   (R sbm estimateMultiplexSBM(dependent = TRUE), which calls blockmodels):
     kind 0: Bernoulli, exactly two layers; the pair of ties (y1, y2) has four joint categories (00, 01, 10, 11) with a probability per pair of blocks
             (blockmodels BM_bernoulli_multiplex); M step pi_k = tau' I_k tau / tau' M tau;
     kind 1: Gaussian, any number of layers, one L x L covariance matrix shared by all pairs of blocks, one mean vector per pair of blocks
             (blockmodels BM_gaussian_multivariate); the covariance is the one blockmodels uses (residual of the soft mean, not the exact expected square).
   As in blockmodels: missing ties are treated as zeros (.na2zero) and counted as observed, the diagonal is not part of the data, the memberships are
   clamped into [0.1/n, 1 - 0.1/n]; the ICL counts every parameter with one log(number of observed pairs of all layers):
   ICL = PL - 1/2 [ npar log(ndata) + (Q - 1) log n ], ndata = n(n-1) L (directed) or n(n-1)/2 L (undirected).
   npar: Bernoulli 3 per pair of blocks; Gaussian L per pair of blocks plus L^2 (the full covariance matrix, as blockmodels counts it); pairs of blocks Q^2 or Q(Q+1)/2.
   Input (column v1): protocol, n, directed, L, Qmin, Qmax, seed, restarts, kind, then the layers (layer-major, row-major n x n; missing = 0).
   Output (column v2): per Q: ICL, J, PL, H, npar, Q, tau (n x Q), Bernoulli: pi 00, 01, 10, 11 (Q x Q each) / Gaussian: mu of the L layers (Q x Q each) and
   Sigma (L x L), then alpha (Q). Square one-mode data only; the structures keep the row and column sides apart (n x n here) so that a two-mode version can follow.
   ==================================================================================================================== */
#define DEP_PIMIN 1e-9
typedef struct {
	int n, L, directed, kind, K;      /* K = number of joint categories (4) for Bernoulli */
	double **Y, **Yt;                 /* layers (0 for missing and diagonal), transposes (directed only) */
	double **I, **It;                 /* Bernoulli: indicator matrices of the joint categories, transposes */
	double *M;                        /* observed cells (off-diagonal ones) */
	double *S;                        /* Gaussian: sums over the cells of y_k1 y_k2 (L x L) */
	double ndata, ncell;              /* number of observed pairs of all layers; number of ordered cells n(n-1) */
} Dx;

typedef struct { int Q; double *tau, *alpha, **pi, *Sig, *Sinv; double logdet, PL, H, J, icl, npar; } DFit;

static void dfit_alloc(const Dx *g, DFit *f, int Q) {
	int k, nk = g->kind == 0 ? g->K : g->L;
	f->Q = Q; f->tau = calloc((size_t)g->n * Q, sizeof(double)); f->alpha = calloc(Q, sizeof(double));
	f->pi = calloc(nk, sizeof(double *)); for (k = 0; k < nk; k++) f->pi[k] = calloc((size_t)Q * Q, sizeof(double));
	f->Sig = calloc((size_t)g->L * g->L, sizeof(double)); f->Sinv = calloc((size_t)g->L * g->L, sizeof(double));
}
static void dfit_free(const Dx *g, DFit *f) {
	int k, nk = g->kind == 0 ? g->K : g->L;
	for (k = 0; k < nk; k++) free(f->pi[k]);
	free(f->tau); free(f->alpha); free(f->pi); free(f->Sig); free(f->Sinv); memset(f, 0, sizeof(*f));
}

/* inverse and log determinant of a symmetric L x L matrix by the Jacobi eigenvalue method; eigenvalues are floored at 1e-10 times the largest one */
static void sym_inv_logdet(const double *A, int L, double *Ainv, double *logdet) {
	int i, j, k, sweep;
	double *a = malloc(sizeof(double) * L * L), *v = calloc((size_t)L * L, sizeof(double)), *ev = malloc(sizeof(double) * L), emax = 0;
	memcpy(a, A, sizeof(double) * L * L);
	for (i = 0; i < L; i++) v[i * L + i] = 1;
	for (sweep = 0; sweep < 60; sweep++) {
		double off = 0;
		for (i = 0; i < L; i++) for (j = i + 1; j < L; j++) off += a[i * L + j] * a[i * L + j];
		if (off < 1e-30) break;
		for (i = 0; i < L - 1; i++) for (j = i + 1; j < L; j++) {
			double apq = a[i * L + j], th, t, c, s;
			if (fabs(apq) < 1e-300) continue;
			th = (a[j * L + j] - a[i * L + i]) / (2 * apq);
			t = (th >= 0 ? 1.0 : -1.0) / (fabs(th) + sqrt(th * th + 1));
			c = 1 / sqrt(t * t + 1); s = t * c;
			for (k = 0; k < L; k++) { double x = a[k * L + i], y = a[k * L + j]; a[k * L + i] = c * x - s * y; a[k * L + j] = s * x + c * y; }
			for (k = 0; k < L; k++) { double x = a[i * L + k], y = a[j * L + k]; a[i * L + k] = c * x - s * y; a[j * L + k] = s * x + c * y; }
			for (k = 0; k < L; k++) { double x = v[k * L + i], y = v[k * L + j]; v[k * L + i] = c * x - s * y; v[k * L + j] = s * x + c * y; }
		}
	}
	for (i = 0; i < L; i++) { ev[i] = a[i * L + i]; if (ev[i] > emax) emax = ev[i]; }
	if (emax <= 0) emax = 1;
	*logdet = 0;
	for (i = 0; i < L; i++) { if (ev[i] < 1e-10 * emax) ev[i] = 1e-10 * emax; *logdet += log(ev[i]); }
	for (i = 0; i < L; i++) for (j = 0; j < L; j++) { double s = 0; for (k = 0; k < L; k++) s += v[i * L + k] * v[j * L + k] / ev[k]; Ainv[i * L + j] = s; }
	free(a); free(v); free(ev);
}

/* block statistics of a data matrix D (n x n): B = tau' D tau (Q x Q); tmp is n x Q */
static void dep_bstat(const double *D, int n, const double *tau, int Q, double *tmp, double *B) {
	int a, b, i;
	dmm_n(D, n, tau, Q, tmp);
	for (a = 0; a < Q; a++) for (b = 0; b < Q; b++) { double s = 0; for (i = 0; i < n; i++) s += tau[(size_t)i * Q + a] * tmp[(size_t)i * Q + b]; B[a * Q + b] = s; }
}

/* M step; returns PL */
static double dep_mstep(const Dx *g, DFit *f, double *tmp) {
	int n = g->n, Q = f->Q, a, b, i, k, k1, k2, L = g->L, QQ = Q * Q;
	double pl = 0, scale = g->directed ? 1.0 : 0.5;
	double *N = malloc(sizeof(double) * QQ), *B = malloc(sizeof(double) * QQ);
	for (a = 0; a < Q; a++) { double s = 0; for (i = 0; i < n; i++) s += f->tau[(size_t)i * Q + a]; f->alpha[a] = s / n; }
	for (i = 0; i < n; i++) for (a = 0; a < Q; a++) { double t = f->tau[(size_t)i * Q + a]; pl += t * log(t > 1e-300 ? f->alpha[a] : 1.0); }
	dep_bstat(g->M, n, f->tau, Q, tmp, N);
	if (g->kind == 0) {
		for (k = 0; k < g->K; k++) {
			dep_bstat(g->I[k], n, f->tau, Q, tmp, B);
			for (a = 0; a < QQ; a++) {
				double p = N[a] > 1e-12 ? B[a] / N[a] : 0.0;
				if (p < DEP_PIMIN) p = DEP_PIMIN;
				f->pi[k][a] = p; pl += scale * B[a] * log(p);
			}
		}
	}
	else {
		double *A = malloc(sizeof(double) * QQ * L), *R = malloc(sizeof(double) * (size_t)n * n * L), *T = malloc(sizeof(double) * (size_t)n * Q), *Pm = malloc(sizeof(double) * L * L), quad = 0;
		for (k = 0; k < L; k++) {
			dep_bstat(g->Y[k], n, f->tau, Q, tmp, A + (size_t)k * QQ);
			for (a = 0; a < QQ; a++) f->pi[k][a] = N[a] > 1e-12 ? A[(size_t)k * QQ + a] / N[a] : 0.0;
		}
		/* residuals of the soft mean: y_ij - sum_ab tau_ia tau_jb mu_ab, diagonal zero */
		for (k = 0; k < L; k++) {
			double *Rk = R + (size_t)k * n * n;
			for (i = 0; i < n; i++) for (b = 0; b < Q; b++) { double s = 0; for (a = 0; a < Q; a++) s += f->tau[(size_t)i * Q + a] * f->pi[k][a * Q + b]; T[(size_t)i * Q + b] = s; }
			for (i = 0; i < n; i++) {
				int j;
				for (j = 0; j < n; j++) {
					double s = 0;
					if (i == j) { Rk[(size_t)i * n + j] = 0; continue; }
					for (b = 0; b < Q; b++) s += T[(size_t)i * Q + b] * f->tau[(size_t)j * Q + b];
					Rk[(size_t)i * n + j] = g->Y[k][(size_t)i * n + j] - s;
				}
			}
		}
		for (k1 = 0; k1 < L; k1++) for (k2 = k1; k2 < L; k2++) {
			double s = 0; long c; const double *r1 = R + (size_t)k1 * n * n, *r2 = R + (size_t)k2 * n * n;
			for (c = 0; c < (long)n * n; c++) s += r1[c] * r2[c];
			f->Sig[k1 * L + k2] = f->Sig[k2 * L + k1] = s / g->ncell;
		}
		sym_inv_logdet(f->Sig, L, f->Sinv, &f->logdet);
		for (k1 = 0; k1 < L; k1++) for (k2 = 0; k2 < L; k2++) Pm[k1 * L + k2] = f->Sinv[k1 * L + k2];
		/* PL = -N L/2 log 2pi - N/2 log det - 1/2 sum P_k1k2 S_k1k2 + sum_ab [ mu' P A_ab - N_ab/2 mu' P mu ] */
		pl += scale * (-0.5 * g->ncell * L * log(2 * M_PI) - 0.5 * g->ncell * f->logdet);
		for (k1 = 0; k1 < L; k1++) for (k2 = 0; k2 < L; k2++) quad += Pm[k1 * L + k2] * g->S[k1 * L + k2];
		pl += scale * (-0.5 * quad);
		for (a = 0; a < QQ; a++) {
			double mPA = 0, mPm = 0;
			for (k1 = 0; k1 < L; k1++) for (k2 = 0; k2 < L; k2++) {
				mPA += f->pi[k1][a] * Pm[k1 * L + k2] * A[(size_t)k2 * QQ + a];
				mPm += f->pi[k1][a] * Pm[k1 * L + k2] * f->pi[k2][a];
			}
			pl += scale * (mPA - 0.5 * N[a] * mPm);
		}
		free(A); free(R); free(T); free(Pm);
	}
	free(N); free(B);
	return pl;
}

/* one sweep of the fixed-point E step; returns the largest change of tau */
static double dep_estep(const Dx *g, DFit *f, double *U, double *Vv, double *Z) {
	int n = g->n, Q = f->Q, a, b, i, k, k1, k2, L = g->L, pass, npass = g->directed ? 2 : 1;
	double mx = 0, tol = 0.1 / n;
	for (i = 0; i < n; i++) for (a = 0; a < Q; a++) Z[(size_t)i * Q + a] = log(f->alpha[a] > 1e-300 ? f->alpha[a] : 1e-300);
	if (g->kind == 0) {
		for (k = 0; k < g->K; k++) for (pass = 0; pass < npass; pass++) {
			dmm_n(pass ? g->It[k] : g->I[k], n, f->tau, Q, U);
			for (i = 0; i < n; i++) for (a = 0; a < Q; a++) {
				double s = 0;
				for (b = 0; b < Q; b++) s += U[(size_t)i * Q + b] * log(pass ? f->pi[k][b * Q + a] : f->pi[k][a * Q + b]);
				Z[(size_t)i * Q + a] += s;
			}
		}
	}
	else {
		double *PM = malloc(sizeof(double) * L), *U1 = malloc(sizeof(double) * (size_t)n * Q * L);
		for (pass = 0; pass < npass; pass++) {
			dmm_n(g->M, n, f->tau, Q, Vv);
			for (k = 0; k < L; k++) dmm_n(pass ? g->Yt[k] : g->Y[k], n, f->tau, Q, U1 + (size_t)k * n * Q);
			for (a = 0; a < Q; a++) for (b = 0; b < Q; b++) {
				double mPm = 0, *w = PM;
				int qq = pass ? b * Q + a : a * Q + b;
				for (k1 = 0; k1 < L; k1++) { double s = 0; for (k2 = 0; k2 < L; k2++) s += f->Sinv[k1 * L + k2] * f->pi[k2][qq]; w[k1] = s; mPm += s * f->pi[k1][qq]; }
				for (i = 0; i < n; i++) {
					double s = -0.5 * mPm * Vv[(size_t)i * Q + b];
					for (k = 0; k < L; k++) s += w[k] * U1[(size_t)k * n * Q + (size_t)i * Q + b];
					Z[(size_t)i * Q + a] += s;
				}
			}
		}
		free(PM); free(U1);
	}
	for (i = 0; i < n; i++) {
		double m = -1e300, sum = 0, s2 = 0;
		for (a = 0; a < Q; a++) if (Z[(size_t)i * Q + a] > m) m = Z[(size_t)i * Q + a];
		for (a = 0; a < Q; a++) { Z[(size_t)i * Q + a] = exp(Z[(size_t)i * Q + a] - m); sum += Z[(size_t)i * Q + a]; }
		for (a = 0; a < Q; a++) { double t = Z[(size_t)i * Q + a] / sum; if (t < tol) t = tol; else if (t > 1 - tol) t = 1 - tol; Z[(size_t)i * Q + a] = t; s2 += t; }
		for (a = 0; a < Q; a++) { double t = Z[(size_t)i * Q + a] / s2, d = fabs(t - f->tau[(size_t)i * Q + a]); if (d > mx) mx = d; f->tau[(size_t)i * Q + a] = t; }
	}
	return mx;
}

static void dep_vem(const Dx *g, DFit *f) {
	int n = g->n, Q = f->Q, it, sw, i, a;
	double *U = malloc(sizeof(double) * (size_t)n * Q), *Vv = malloc(sizeof(double) * (size_t)n * Q), *Z = malloc(sizeof(double) * (size_t)n * Q);
	double jold = -1e300, pl = 0, h = 0, cells = g->directed ? (double)Q * Q : (double)Q * (Q + 1) / 2;
	for (it = 0; it < 300; it++) {
		pl = dep_mstep(g, f, Z);
		for (sw = 0; sw < 10; sw++) if (dep_estep(g, f, U, Vv, Z) < 1e-3) break;
		pl = dep_mstep(g, f, Z);
		h = 0;
		for (i = 0; i < n; i++) for (a = 0; a < Q; a++) { double t = f->tau[(size_t)i * Q + a]; h -= t * log(t > 1e-300 ? t : 1e-300); }
		if (fabs(pl + h - jold) < 1e-7 * (1 + fabs(pl + h))) { jold = pl + h; break; }
		jold = pl + h;
	}
	f->PL = pl; f->H = h; f->J = pl + h;
	f->npar = (g->kind == 0 ? 3 * cells : (double)g->L * cells + (double)g->L * g->L) + (Q - 1);
	f->icl = pl - 0.5 * ((f->npar - (Q - 1)) * log(g->ndata) + (Q - 1) * log((double)n));
	free(U); free(Vv); free(Z);
}

static void dep_features(const Dx *g, double *V, int dim) {   /* standardised rows of all layers (as the independent model) */
	int n = g->n, l, i, j, c = 0;
	for (l = 0; l < g->L; l++) {
		double s = 0, s2 = 0, cnt = 0, mu, sd;
		for (i = 0; i < n; i++) for (j = 0; j < n; j++) if (i != j) { double y = g->Y[l][(size_t)i * n + j]; s += y; s2 += y * y; cnt++; }
		mu = cnt > 0 ? s / cnt : 0; sd = cnt > 1 ? sqrt(fmax(s2 / cnt - mu * mu, 1e-12)) : 1;
		for (i = 0; i < n; i++) {
			for (j = 0; j < n; j++) V[(size_t)i * dim + c + j] = i != j ? (g->Y[l][(size_t)i * n + j] - mu) / sd : 0;
			if (g->directed) for (j = 0; j < n; j++) V[(size_t)i * dim + c + n + j] = i != j ? (g->Y[l][(size_t)j * n + i] - mu) / sd : 0;
		}
		c += n * (g->directed ? 2 : 1);
	}
}

static int run_dep(const Dx *g, int Qmin, int Qmax, int restarts, Rng *rng, double *out, long *offp) {
	int n = g->n, dim = g->L * g->n * (g->directed ? 2 : 1), Q, r, i, a, k, nk = g->kind == 0 ? g->K : g->L;
	double *V = malloc(sizeof(double) * (size_t)n * dim);
	DFit prev; int have_prev = 0;
	long off = *offp;
	if (!V) return 909;
	dep_features(g, V, dim);
	for (Q = Qmin; Q <= Qmax; Q++) {
		DFit best; int have = 0; int *lab = malloc(sizeof(int) * n);
		int ns = restarts + 1 + (have_prev ? Q - 1 : 0);
		for (r = 0; r < ns; r++) {
			DFit f; dfit_alloc(g, &f, Q);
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
			dep_vem(g, &f);
			if (!have || f.icl > best.icl) { if (have) dfit_free(g, &best); best = f; have = 1; } else dfit_free(g, &f);
		}
		free(lab);
		out[off++] = best.icl; out[off++] = best.J; out[off++] = best.PL; out[off++] = best.H; out[off++] = best.npar; out[off++] = Q;
		for (i = 0; i < n * Q; i++) out[off++] = best.tau[i];
		for (k = 0; k < nk; k++) for (i = 0; i < Q * Q; i++) out[off++] = best.pi[k][i];
		if (g->kind == 1) for (i = 0; i < g->L * g->L; i++) out[off++] = best.Sig[i];
		for (a = 0; a < Q; a++) out[off++] = best.alpha[a];
		if (have_prev) dfit_free(g, &prev);
		prev = best; have_prev = 1;
	}
	if (have_prev) dfit_free(g, &prev);
	free(V);
	*offp = off;
	return 0;
}

static int dep_entry(void) {
	ST_double v; int n, directed, L, Qmin, Qmax, restarts, kind, l, k; unsigned long long seed; long i, j, p, hdr, NN; Dx g; Rng rng; double *out; long off = 0, tot;
	SF_vdata(1, 1, &v); if (v != SBM_PROTOCOL) { SF_error("sbm_vem: protocol mismatch\n"); return 198; }
	SF_vdata(1, 2, &v); n = (int)v; SF_vdata(1, 3, &v); directed = (int)v; SF_vdata(1, 4, &v); L = (int)v;
	SF_vdata(1, 5, &v); Qmin = (int)v; SF_vdata(1, 6, &v); Qmax = (int)v; SF_vdata(1, 7, &v); seed = (unsigned long long)v; SF_vdata(1, 8, &v); restarts = (int)v;
	SF_vdata(1, 9, &v); kind = (int)v;
	if (n < 3 || L < 2 || L > 20 || Qmin < 1 || Qmax < Qmin || Qmax > n || (kind != 0 && kind != 1) || (kind == 0 && L != 2)) { SF_error("sbm_vem: invalid dependent multiplex block\n"); return 198; }
	hdr = 9; NN = (long)n * n;
	memset(&g, 0, sizeof(g)); g.n = n; g.L = L; g.directed = directed; g.kind = kind; g.K = kind == 0 ? 4 : 0;
	g.Y = calloc(L, sizeof(double *)); g.Yt = calloc(L, sizeof(double *)); g.M = calloc(NN, sizeof(double));
	g.S = calloc((size_t)L * L, sizeof(double));
	for (l = 0; l < L; l++) {
		g.Y[l] = calloc(NN, sizeof(double));
		for (i = 0; i < n; i++) for (j = 0; j < n; j++) {
			if (i == j) continue;
			p = hdr + (long)l * NN + i * n + j + 1;
			SF_vdata(1, (ST_int)p, &v);
			if (SF_is_missing(v)) v = 0;   /* as R: NA becomes 0 and counts as observed */
			g.Y[l][i * n + j] = kind == 0 ? (v > 0 ? 1.0 : 0.0) : (double)v;
		}
	}
	for (i = 0; i < n; i++) for (j = 0; j < n; j++) if (i != j) g.M[i * n + j] = 1;
	g.ncell = (double)n * (n - 1);
	g.ndata = (directed ? g.ncell : g.ncell / 2) * L;
	for (k = 0; k < L; k++) for (l = k; l < L; l++) { double s = 0; for (i = 0; i < NN; i++) s += g.Y[k][i] * g.Y[l][i]; g.S[k * L + l] = g.S[l * L + k] = s; }
	if (kind == 0) {
		g.I = calloc(4, sizeof(double *)); g.It = calloc(4, sizeof(double *));
		for (k = 0; k < 4; k++) {
			int b1 = (k >> 1) & 1, b2 = k & 1;
			g.I[k] = calloc(NN, sizeof(double));
			for (i = 0; i < n; i++) for (j = 0; j < n; j++) if (i != j) g.I[k][i * n + j] = ((int)g.Y[0][i * n + j] == b1 && (int)g.Y[1][i * n + j] == b2) ? 1.0 : 0.0;
			if (directed) { g.It[k] = calloc(NN, sizeof(double)); for (i = 0; i < n; i++) for (j = 0; j < n; j++) g.It[k][i * n + j] = g.I[k][j * n + i]; }
		}
	}
	if (directed) for (l = 0; l < L; l++) { g.Yt[l] = calloc(NN, sizeof(double)); for (i = 0; i < n; i++) for (j = 0; j < n; j++) g.Yt[l][i * n + j] = g.Y[l][j * n + i]; }
	tot = 0;
	for (i = Qmin; i <= Qmax; i++) tot += 6 + (long)n * i + (long)(kind == 0 ? 4 : L) * i * i + (kind == 1 ? (long)L * L : 0) + i;
	out = malloc(sizeof(double) * tot); rng_seed(&rng, seed);
	{ int rc = run_dep(&g, Qmin, Qmax, restarts, &rng, out, &off); if (rc) return rc; }
	for (i = 0; i < off; i++) SF_vstore(2, (ST_int)(i + 1), (ST_double)out[i]);
	free(out);
	return 0;
}
