/* ====================================================================================================================
   Dependent multiplex block model for two-mode layers (code 23): L layers on the same two groups of actors (n1 x n2 matrices), shared blocks per mode, the
   layers NOT independent given the blocks (R sbm estimateMultiplexSBM(dependent = TRUE) on bipartite layers, which calls the latent block versions of
   blockmodels BM_bernoulli_multiplex and BM_gaussian_multivariate). Same model, M step and fixed-point E step as the one-mode engine (sbm_multidep.inc):
     kind 0: Bernoulli, exactly two layers, four joint tie patterns with a probability per pair of blocks;
     kind 1: Gaussian, any number of layers, a mean vector per pair of blocks and one covariance matrix (residual of the soft mean) shared by all pairs.
   Missing ties count as 0 and as observed; every cell is data (no diagonal). Memberships are clamped into [0.1/n, 1 - 0.1/n].
   (the quadratic mean term of PL counts the pairs (i, j) with i != j only, as blockmodels does for two-mode data)
   ICL = PL - 1/2 [ npar log(n1 n2 L) + (Q1 - 1) log n1 + (Q2 - 1) log n2 ], npar = 3 Q1 Q2 (Bernoulli) or L Q1 Q2 + L^2 (Gaussian, as blockmodels counts).
   Input (column v1): protocol, n1, n2, L, Q1min, Q1max, Q2min, Q2max, seed, restarts, kind, then the layers (layer-major, row-major n1 x n2).
   Output (column v2) per (Q1, Q2) (Q2 fastest): ICL, J, PL, H, npar, Q1, Q2, tau1 (n1 x Q1), tau2 (n2 x Q2), pi (K or L matrices Q1 x Q2), Sigma (L x L, Gaussian),
   alpha1 (Q1), alpha2 (Q2).
   ==================================================================================================================== */
typedef struct {
	int n1, n2, L, kind, K;
	double **Y, **I;                  /* layers and joint-category indicators, n1 x n2 */
	double S[400], ndata;             /* Gaussian: sums of y_k1 y_k2 */
} D2x;
typedef struct { int Q1, Q2; double *t1, *t2, *a1, *a2, **pi, Sig[400], Sinv[400], logdet, PL, H, J, icl, npar; } D2Fit;

static void d2_alloc(const D2x *g, D2Fit *f, int Q1, int Q2) {
	int k, nk = g->kind == 0 ? g->K : g->L;
	f->Q1 = Q1; f->Q2 = Q2; f->t1 = calloc((size_t)g->n1 * Q1, sizeof(double)); f->t2 = calloc((size_t)g->n2 * Q2, sizeof(double));
	f->a1 = calloc(Q1, sizeof(double)); f->a2 = calloc(Q2, sizeof(double));
	f->pi = calloc(nk, sizeof(double *)); for (k = 0; k < nk; k++) f->pi[k] = calloc((size_t)Q1 * Q2, sizeof(double));
}
static void d2_free(const D2x *g, D2Fit *f) {
	int k, nk = g->kind == 0 ? g->K : g->L;
	for (k = 0; k < nk; k++) free(f->pi[k]);
	free(f->t1); free(f->t2); free(f->a1); free(f->a2); free(f->pi);
}
/* out (r x q) = D (r x c) * T (c x q) */
static void d2_mm(const double *D, int r, int c, const double *T, int q, double *out) {
	int i, j, b;
	for (i = 0; i < r; i++) for (b = 0; b < q; b++) out[(size_t)i * q + b] = 0;
	for (i = 0; i < r; i++) for (j = 0; j < c; j++) { double d = D[(size_t)i * c + j]; if (d != 0) for (b = 0; b < q; b++) out[(size_t)i * q + b] += d * T[(size_t)j * q + b]; }
}
/* out (c x q) = D' (c x r) * T (r x q) */
static void d2_mtm(const double *D, int r, int c, const double *T, int q, double *out) {
	int i, j, b;
	for (j = 0; j < c; j++) for (b = 0; b < q; b++) out[(size_t)j * q + b] = 0;
	for (i = 0; i < r; i++) for (j = 0; j < c; j++) { double d = D[(size_t)i * c + j]; if (d != 0) for (b = 0; b < q; b++) out[(size_t)j * q + b] += d * T[(size_t)i * q + b]; }
}
/* B (Q1 x Q2) = t1' D t2 */
static void d2_bstat(const double *D, const D2x *g, const D2Fit *f, double *B) {
	int a, b, i, Q1 = f->Q1, Q2 = f->Q2;
	double *tmp = malloc(sizeof(double) * (size_t)g->n1 * Q2);
	d2_mm(D, g->n1, g->n2, f->t2, Q2, tmp);
	for (a = 0; a < Q1; a++) for (b = 0; b < Q2; b++) { double s = 0; for (i = 0; i < g->n1; i++) s += f->t1[(size_t)i * Q1 + a] * tmp[(size_t)i * Q2 + b]; B[a * Q2 + b] = s; }
	free(tmp);
}

static double d2_mstep(const D2x *g, D2Fit *f) {
	int n1 = g->n1, n2 = g->n2, Q1 = f->Q1, Q2 = f->Q2, a, b, i, j, k, k1, k2, L = g->L, QQ = Q1 * Q2;
	double pl = 0, *N = malloc(sizeof(double) * QQ), *B = malloc(sizeof(double) * QQ), *s1 = calloc(Q1, sizeof(double)), *s2 = calloc(Q2, sizeof(double));
	for (a = 0; a < Q1; a++) { for (i = 0; i < n1; i++) s1[a] += f->t1[(size_t)i * Q1 + a]; f->a1[a] = s1[a] / n1; }
	for (b = 0; b < Q2; b++) { for (j = 0; j < n2; j++) s2[b] += f->t2[(size_t)j * Q2 + b]; f->a2[b] = s2[b] / n2; }
	for (i = 0; i < n1; i++) for (a = 0; a < Q1; a++) { double t = f->t1[(size_t)i * Q1 + a]; pl += t * log(t > 1e-300 ? f->a1[a] : 1.0); }
	for (j = 0; j < n2; j++) for (b = 0; b < Q2; b++) { double t = f->t2[(size_t)j * Q2 + b]; pl += t * log(t > 1e-300 ? f->a2[b] : 1.0); }
	for (a = 0; a < Q1; a++) for (b = 0; b < Q2; b++) N[a * Q2 + b] = s1[a] * s2[b];
	if (g->kind == 0) {
		for (k = 0; k < g->K; k++) {
			d2_bstat(g->I[k], g, f, B);
			for (a = 0; a < QQ; a++) { double p = N[a] > 1e-12 ? B[a] / N[a] : 0.0; if (p < DEP_PIMIN) p = DEP_PIMIN; f->pi[k][a] = p; pl += B[a] * log(p); }
		}
	}
	else {
		double *Nz = malloc(sizeof(double) * QQ), *A = malloc(sizeof(double) * QQ * L), *R = malloc(sizeof(double) * (size_t)n1 * n2 * L), *T = malloc(sizeof(double) * (size_t)n1 * Q2), quad = 0, ncell = (double)n1 * n2;
		for (k = 0; k < L; k++) {
			d2_bstat(g->Y[k], g, f, A + (size_t)k * QQ);
			for (a = 0; a < QQ; a++) f->pi[k][a] = N[a] > 1e-12 ? A[(size_t)k * QQ + a] / N[a] : 0.0;
		}
		for (k = 0; k < L; k++) {
			double *Rk = R + (size_t)k * n1 * n2;
			for (i = 0; i < n1; i++) for (b = 0; b < Q2; b++) { double s = 0; for (a = 0; a < Q1; a++) s += f->t1[(size_t)i * Q1 + a] * f->pi[k][a * Q2 + b]; T[(size_t)i * Q2 + b] = s; }
			for (i = 0; i < n1; i++) for (j = 0; j < n2; j++) {
				double s = 0;
				for (b = 0; b < Q2; b++) s += T[(size_t)i * Q2 + b] * f->t2[(size_t)j * Q2 + b];
				Rk[(size_t)i * n2 + j] = g->Y[k][(size_t)i * n2 + j] - s;
			}
		}
		for (k1 = 0; k1 < L; k1++) for (k2 = k1; k2 < L; k2++) {
			double s = 0; long c; const double *r1 = R + (size_t)k1 * n1 * n2, *r2 = R + (size_t)k2 * n1 * n2;
			for (c = 0; c < (long)n1 * n2; c++) s += r1[c] * r2[c];
			f->Sig[k1 * L + k2] = f->Sig[k2 * L + k1] = s / ncell;
		}
		sym_inv_logdet(f->Sig, L, f->Sinv, &f->logdet);
		pl += -0.5 * ncell * L * log(2 * M_PI) - 0.5 * ncell * f->logdet;
		for (k1 = 0; k1 < L; k1++) for (k2 = 0; k2 < L; k2++) quad += f->Sinv[k1 * L + k2] * g->S[k1 * L + k2];
		pl += -0.5 * quad;
		/* blockmodels' PL uses the ones matrix with its diagonal removed (MonesZ, also for rectangular data) in the quadratic mean term */
		for (a = 0; a < Q1; a++) for (b = 0; b < Q2; b++) { double sd = 0; for (i = 0; i < (n1 < n2 ? n1 : n2); i++) sd += f->t1[(size_t)i * Q1 + a] * f->t2[(size_t)i * Q2 + b]; Nz[a * Q2 + b] = N[a * Q2 + b] - sd; }
		for (a = 0; a < QQ; a++) {
			double mPA = 0, mPm = 0;
			for (k1 = 0; k1 < L; k1++) for (k2 = 0; k2 < L; k2++) {
				mPA += f->pi[k1][a] * f->Sinv[k1 * L + k2] * A[(size_t)k2 * QQ + a];
				mPm += f->pi[k1][a] * f->Sinv[k1 * L + k2] * f->pi[k2][a];
			}
			pl += mPA - 0.5 * Nz[a] * mPm;
		}
		free(A); free(R); free(T); free(Nz);
	}
	free(N); free(B); free(s1); free(s2);
	return pl;
}

/* normalise the rows of Z (n x Q, log scale) into tau with the clamp; returns the largest change */
static double d2_norm(double *Z, double *tau, int n, int Q) {
	int i, a; double mx = 0, tol = 0.1 / n;
	for (i = 0; i < n; i++) {
		double m = -1e300, sum = 0, s2 = 0;
		for (a = 0; a < Q; a++) if (Z[(size_t)i * Q + a] > m) m = Z[(size_t)i * Q + a];
		for (a = 0; a < Q; a++) { Z[(size_t)i * Q + a] = exp(Z[(size_t)i * Q + a] - m); sum += Z[(size_t)i * Q + a]; }
		for (a = 0; a < Q; a++) { double t = Z[(size_t)i * Q + a] / sum; if (t < tol) t = tol; else if (t > 1 - tol) t = 1 - tol; Z[(size_t)i * Q + a] = t; s2 += t; }
		for (a = 0; a < Q; a++) { double t = Z[(size_t)i * Q + a] / s2, d = fabs(t - tau[(size_t)i * Q + a]); if (d > mx) mx = d; tau[(size_t)i * Q + a] = t; }
	}
	return mx;
}

/* one E sweep: side 0 updates the row actors given the column memberships, side 1 the other way round */
static double d2_estep(const D2x *g, D2Fit *f, int side) {
	int n1 = g->n1, n2 = g->n2, Q1 = f->Q1, Q2 = f->Q2, L = g->L, a, b, i, k, k1, k2;
	int nr = side ? n2 : n1, nq = side ? Q2 : Q1, no = side ? Q1 : Q2, nother = side ? n1 : n2;   /* own side size, own blocks, other-side blocks */
	const double *own_alpha = side ? f->a2 : f->a1, *oth = side ? f->t1 : f->t2;
	double *Z = malloc(sizeof(double) * (size_t)nr * nq), *U = malloc(sizeof(double) * (size_t)nr * no), mx;
	(void)nother;
	for (i = 0; i < nr; i++) for (a = 0; a < nq; a++) Z[(size_t)i * nq + a] = log(own_alpha[a] > 1e-300 ? own_alpha[a] : 1e-300);
	#define PIAB(kk, a, b) (side ? f->pi[kk][(b) * Q2 + (a)] : f->pi[kk][(a) * Q2 + (b)])   /* a own block, b other-side block */
	if (g->kind == 0) {
		for (k = 0; k < g->K; k++) {
			if (side) d2_mtm(g->I[k], n1, n2, oth, no, U); else d2_mm(g->I[k], n1, n2, oth, no, U);
			for (i = 0; i < nr; i++) for (a = 0; a < nq; a++) { double s = 0; for (b = 0; b < no; b++) s += U[(size_t)i * no + b] * log(PIAB(k, a, b)); Z[(size_t)i * nq + a] += s; }
		}
	}
	else {
		double *U1 = malloc(sizeof(double) * (size_t)nr * no * L), *V = calloc((size_t)no, sizeof(double)), *w = malloc(sizeof(double) * L);
		int j2, nn = side ? n1 : n2;
		for (b = 0; b < no; b++) for (j2 = 0; j2 < nn; j2++) V[b] += oth[(size_t)j2 * no + b];
		for (k = 0; k < L; k++) { if (side) d2_mtm(g->Y[k], n1, n2, oth, no, U1 + (size_t)k * nr * no); else d2_mm(g->Y[k], n1, n2, oth, no, U1 + (size_t)k * nr * no); }
		for (a = 0; a < nq; a++) for (b = 0; b < no; b++) {
			double mPm = 0;
			for (k1 = 0; k1 < L; k1++) { double s = 0; for (k2 = 0; k2 < L; k2++) s += f->Sinv[k1 * L + k2] * PIAB(k2, a, b); w[k1] = s; mPm += s * PIAB(k1, a, b); }
			for (i = 0; i < nr; i++) {
				double s = -0.5 * mPm * V[b];
				for (k = 0; k < L; k++) s += w[k] * U1[(size_t)k * nr * no + (size_t)i * no + b];
				Z[(size_t)i * nq + a] += s;
			}
		}
		free(U1); free(V); free(w);
	}
	#undef PIAB
	mx = d2_norm(Z, side ? f->t2 : f->t1, nr, nq);
	free(Z); free(U);
	return mx;
}

static void d2_vem(const D2x *g, D2Fit *f) {
	int it, sw, i, a, n1 = g->n1, n2 = g->n2, Q1 = f->Q1, Q2 = f->Q2;
	double jold = -1e300, pl = 0, h = 0;
	for (it = 0; it < 300; it++) {
		pl = d2_mstep(g, f);
		for (sw = 0; sw < 10; sw++) { double m1 = d2_estep(g, f, 0), m2 = d2_estep(g, f, 1); if (m1 < 1e-3 && m2 < 1e-3) break; }
		pl = d2_mstep(g, f);
		h = 0;
		for (i = 0; i < n1; i++) for (a = 0; a < Q1; a++) { double t = f->t1[(size_t)i * Q1 + a]; h -= t * log(t > 1e-300 ? t : 1e-300); }
		for (i = 0; i < n2; i++) for (a = 0; a < Q2; a++) { double t = f->t2[(size_t)i * Q2 + a]; h -= t * log(t > 1e-300 ? t : 1e-300); }
		if (fabs(pl + h - jold) < 1e-7 * (1 + fabs(pl + h))) { jold = pl + h; break; }
		jold = pl + h;
	}
	f->PL = pl; f->H = h; f->J = pl + h;
	f->npar = (g->kind == 0 ? 3.0 * Q1 * Q2 : (double)g->L * Q1 * Q2 + (double)g->L * g->L) + (Q1 - 1) + (Q2 - 1);
	f->icl = pl - 0.5 * ((f->npar - (Q1 - 1) - (Q2 - 1)) * log(g->ndata) + (Q1 - 1) * log((double)n1) + (Q2 - 1) * log((double)n2));
}

/* standardised rows of all layers: side 0 rows (length L n2), side 1 columns (length L n1) */
static void d2_features(const D2x *g, double *V, int side) {
	int n1 = g->n1, n2 = g->n2, l, i, j, c = 0, nr = side ? n2 : n1, nc = side ? n1 : n2;
	for (l = 0; l < g->L; l++) {
		double s = 0, s2 = 0, cnt = (double)n1 * n2, mu, sd;
		for (i = 0; i < n1; i++) for (j = 0; j < n2; j++) { double y = g->Y[l][(size_t)i * n2 + j]; s += y; s2 += y * y; }
		mu = s / cnt; sd = sqrt(fmax(s2 / cnt - mu * mu, 1e-12));
		for (i = 0; i < nr; i++) for (j = 0; j < nc; j++) V[(size_t)i * g->L * nc + c + j] = ((side ? g->Y[l][(size_t)j * n2 + i] : g->Y[l][(size_t)i * n2 + j]) - mu) / sd;
		c += nc;
	}
}

static int d2_entry(void) {
	ST_double v; int n1, n2, L, Q1min, Q1max, Q2min, Q2max, restarts, kind, l, k, Q1, Q2, r, i, a; unsigned long long seed; long j, p, hdr = 11, NN; D2x g; Rng rng; double *out, *V1, *V2; long off = 0, tot = 0;
	SF_vdata(1, 1, &v); if (v != SBM_PROTOCOL) { SF_error("sbm_vem: protocol mismatch\n"); return 198; }
	SF_vdata(1, 2, &v); n1 = (int)v; SF_vdata(1, 3, &v); n2 = (int)v; SF_vdata(1, 4, &v); L = (int)v;
	SF_vdata(1, 5, &v); Q1min = (int)v; SF_vdata(1, 6, &v); Q1max = (int)v; SF_vdata(1, 7, &v); Q2min = (int)v; SF_vdata(1, 8, &v); Q2max = (int)v;
	SF_vdata(1, 9, &v); seed = (unsigned long long)v; SF_vdata(1, 10, &v); restarts = (int)v; SF_vdata(1, 11, &v); kind = (int)v;
	if (n1 < 2 || n2 < 2 || L < 2 || L > 20 || Q1min < 1 || Q1max < Q1min || Q1max > n1 || Q2min < 1 || Q2max < Q2min || Q2max > n2 || (kind != 0 && kind != 1) || (kind == 0 && L != 2)) { SF_error("sbm_vem: invalid two-mode dependent multiplex block\n"); return 198; }
	NN = (long)n1 * n2;
	memset(&g, 0, sizeof(g)); g.n1 = n1; g.n2 = n2; g.L = L; g.kind = kind; g.K = kind == 0 ? 4 : 0;
	g.Y = calloc(L, sizeof(double *));
	for (l = 0; l < L; l++) {
		g.Y[l] = calloc(NN, sizeof(double));
		for (j = 0; j < NN; j++) { p = hdr + (long)l * NN + j + 1; SF_vdata(1, (ST_int)p, &v); if (SF_is_missing(v)) v = 0; g.Y[l][j] = kind == 0 ? (v > 0 ? 1.0 : 0.0) : (double)v; }
	}
	g.ndata = (double)NN * L;
	for (k = 0; k < L; k++) for (l = k; l < L; l++) { double s = 0; for (j = 0; j < NN; j++) s += g.Y[k][j] * g.Y[l][j]; g.S[k * L + l] = g.S[l * L + k] = s; }
	if (kind == 0) {
		g.I = calloc(4, sizeof(double *));
		for (k = 0; k < 4; k++) { int b1 = (k >> 1) & 1, b2 = k & 1; g.I[k] = calloc(NN, sizeof(double)); for (j = 0; j < NN; j++) g.I[k][j] = ((int)g.Y[0][j] == b1 && (int)g.Y[1][j] == b2) ? 1.0 : 0.0; }
	}
	for (Q1 = Q1min; Q1 <= Q1max; Q1++) for (Q2 = Q2min; Q2 <= Q2max; Q2++) tot += 7 + (long)n1 * Q1 + (long)n2 * Q2 + (long)(kind == 0 ? 4 : L) * Q1 * Q2 + (kind == 1 ? (long)L * L : 0) + Q1 + Q2;
	out = malloc(sizeof(double) * tot); rng_seed(&rng, seed);
	V1 = malloc(sizeof(double) * (size_t)n1 * L * n2); V2 = malloc(sizeof(double) * (size_t)n2 * L * n1);
	d2_features(&g, V1, 0); d2_features(&g, V2, 1);
	{
		int *lab1 = malloc(sizeof(int) * n1), *lab2 = malloc(sizeof(int) * n2);
		for (Q1 = Q1min; Q1 <= Q1max; Q1++) for (Q2 = Q2min; Q2 <= Q2max; Q2++) {
			D2Fit best; int have = 0;
			for (r = 0; r <= restarts; r++) {
				D2Fit f; d2_alloc(&g, &f, Q1, Q2);
				kmeans(V1, L * n2, L * n2, NULL, n1, Q1, r == 0 ? 0 : 1, lab1, &rng);
				kmeans(V2, L * n1, L * n1, NULL, n2, Q2, r == 0 ? 0 : 1, lab2, &rng);
				for (i = 0; i < n1; i++) for (a = 0; a < Q1; a++) f.t1[(size_t)i * Q1 + a] = (lab1[i] == a) ? 0.95 + 0.05 / Q1 : 0.05 / Q1;
				for (i = 0; i < n2; i++) for (a = 0; a < Q2; a++) f.t2[(size_t)i * Q2 + a] = (lab2[i] == a) ? 0.95 + 0.05 / Q2 : 0.05 / Q2;
				d2_vem(&g, &f);
				if (!have || f.icl > best.icl) { if (have) d2_free(&g, &best); best = f; have = 1; } else d2_free(&g, &f);
			}
			out[off++] = best.icl; out[off++] = best.J; out[off++] = best.PL; out[off++] = best.H; out[off++] = best.npar; out[off++] = Q1; out[off++] = Q2;
			for (i = 0; i < n1 * Q1; i++) out[off++] = best.t1[i];
			for (i = 0; i < n2 * Q2; i++) out[off++] = best.t2[i];
			for (k = 0; k < (kind == 0 ? 4 : L); k++) for (i = 0; i < Q1 * Q2; i++) out[off++] = best.pi[k][i];
			if (kind == 1) for (i = 0; i < L * L; i++) out[off++] = best.Sig[i];
			for (a = 0; a < Q1; a++) out[off++] = best.a1[a];
			for (a = 0; a < Q2; a++) out[off++] = best.a2[a];
			d2_free(&g, &best);
		}
		free(lab1); free(lab2);
	}
	for (j = 0; j < off; j++) SF_vstore(2, (ST_int)(j + 1), (ST_double)out[j]);
	free(out); free(V1); free(V2);
	return 0;
}
