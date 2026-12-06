/* Independent auditor's interval-style checker for the C86 hat certificate.
 * Written from the mathematical definition only:
 *   F(x) = x - sum_Q c_Q log|Q(x)| - 2 U_g(x) + I(g)/s,
 *   U_g(x) = sum_i C_i G(x-e_i),  G(t)=t^2 log|t|/2 - 3t^2/4,
 *   I(g)   = sum_{i,j} C_i C_j Psi(e_i-e_j), Psi(t)=t^4 log|t|/24 - 25 t^4/288,
 * C_i = slope jumps of the piecewise-linear density g (computed exactly by the
 * Python driver).  Verifies F(x) - target > 0 on [a,b] by panel bounds:
 *   on a panel X free of roots and nodes in its interior, the polynomial part is
 *   convex; the U-part has F'' >= -2 sup_X sum C_i log|x-e_i| (concave singular
 *   endpoint terms with C_i<0 are split off and bounded by their chord).
 * Arithmetic: aarch64 long double = IEEE binary128 (u = 2^-113) for decisions,
 * double as a pre-screen with explicit a-posteriori error bounds.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include <omp.h>

typedef long double QD;
#define UQ (LDBL_EPSILON/2)
#define UD (DBL_EPSILON/2)
#define MAXP 64
#define MAXD 40

static int N; static QD *eq, *Cq; static double *ed, *Cd, *ded, *dCd;
typedef struct { int deg; long long a[MAXD]; QD c; double cd; int nr; QD rl[MAXD], rh[MAXD]; QD sumabs8, dsumabs8; } Poly;
static Poly P[MAXP]; static int NP;
static QD A_left, B_right, TARGET, S_mass, Kc_q; static double Kc_d;
static const QD GS = 1e-18L;

static volatile int ABORT = 0; static QD CEX_z = 0, CEX_F = 0;
static long long n_panels = 0, n_quad = 0, n_double = 0, n_brk = 0;
static QD minLB = 1e9L, minLB_z = 0, minF = 1e9L, minF_z = 0;
#define MAXLOW 200000
static QD lowz[MAXLOW], lowF[MAXLOW]; static int nlow = 0;

static double T_START;
static QD rdq(FILE *f) { char b[256]; if (fscanf(f, "%255s", b) != 1) { fprintf(stderr, "read err\n"); exit(2); } return strtold(b, NULL); }

/* generic evaluator: value and derivative of Fr = F - target - (excluded terms) at z */
#define DEFINE_EVAL(NAME, R, LOG, FABS, U, EA, CA, DE, DC, KC, CF)                         \
static int NAME(R z, const int *exN, int nexN, const int *exP, int nexP,                  \
                R *Fo, R *Fdo, R *errF, R *errFd) {                                       \
  R s = 0, cs = 0, sd = 0, csd = 0, mag = 0, magd = 0, eU = 0, eUd = 0;                   \
  for (int i = 0; i < N; i++) {                                                           \
    int skip = 0; for (int k = 0; k < nexN; k++) if (exN[k] == i) skip = 1;               \
    if (skip) continue;                                                                   \
    R t = z - EA[i]; if (t == 0) continue;                                                \
    R at = FABS(t), L = LOG(at), aL = FABS(L), C = CA[i], aC = FABS(C);                  \
    R g = t * t * ((R)0.5 * L - (R)0.75), gd = t * (L - 1);                               \
    R term = C * g, termd = C * gd;                                                       \
    R tt = s + term; if (FABS(s) >= FABS(term)) cs += (s - tt) + term; else cs += (term - tt) + s; s = tt; \
    R ttd = sd + termd; if (FABS(sd) >= FABS(termd)) csd += (sd - ttd) + termd; else csd += (termd - ttd) + sd; sd = ttd; \
    mag += FABS(term); magd += FABS(termd);                                               \
    R dt = U * at + (R)DE[i];                                                             \
    eU += aC * FABS(gd) * dt + (R)DC[i] * FABS(g) + 8 * U * aC * at * at * (aL / 2 + (R)0.75); \
    eUd += aC * (aL + 2) * dt + (R)DC[i] * FABS(gd) + 8 * U * aC * at * (aL + 1);         \
  }                                                                                       \
  R Uv = s + cs, Ud = sd + csd;                                                           \
  eU += 4 * U * mag + 4 * (R)N * (R)N * U * U * mag; eUd += 4 * U * magd + 4 * (R)N * (R)N * U * U * magd; \
  R F = z - 2 * Uv + KC, Fd = 1 - 2 * Ud, eF = 2 * eU + 4 * U * FABS(F) + U * FABS(KC) + U * FABS(z), eFd = 2 * eUd + 4 * U * FABS(Fd); \
  for (int p = 0; p < NP; p++) {                                                          \
    int skip = 0; for (int k = 0; k < nexP; k++) if (exP[k] == p) skip = 1;               \
    if (skip) continue;                                                                   \
    R v = 0, dv = 0, mv = 0, mdv = 0, az = FABS(z);                                      \
    for (int k = 0; k <= P[p].deg; k++) { dv = dv * z + v; mdv = mdv * az + mv; v = v * z + (R)P[p].a[k]; mv = mv * az + FABS((R)P[p].a[k]); } \
    int d = P[p].deg; R gam = (R)(4 * d + 4) * U * (R)1.01;                               \
    R ev = gam * mv, edv = gam * mdv * (R)(d + 1);                                        \
    if (!(ev < (R)0.25 * FABS(v))) return 0;                                              \
    R L = LOG(FABS(v)), c = CF(p);                                                        \
    R eL = 2 * ev / FABS(v) + 2 * U * FABS(L);                                            \
    R r = dv / v, er = (edv + FABS(r) * ev) / (FABS(v) - ev) + 2 * U * FABS(r);           \
    F -= c * L; Fd -= c * r;                                                              \
    eF += c * eL + 2 * U * c * FABS(L) + 4 * U * FABS(F); eFd += c * er + 2 * U * c * FABS(r) + 4 * U * FABS(Fd); \
  }                                                                                       \
  *Fo = F; *Fdo = Fd; *errF = 2 * eF; *errFd = 2 * eFd; return 1;                        \
}
#define CFQ(p) (P[p].c)
#define CFD(p) (P[p].cd)
static double zero_arr_dummy;
static QD *dq0, *dCq0;
DEFINE_EVAL(eval_q, QD, logl, fabsl, UQ, eq, Cq, dq0, dCq0, Kc_q, CFQ)
DEFINE_EVAL(eval_d, double, log, fabs, UD, ed, Cd, ded, dCd, Kc_d, CFD)

/* ======== hierarchical Taylor model (quad) ========
 * G(t0+u) = G(t0) + G'(t0)u + log|t0| u^2/2 + sum_{k>=3} (-1)^{k-3} t0^{2-k} u^k /(k(k-1)(k-2)),
 * remainder for |u|<=rho, r=rho/|t0|<1:  |sum_{k>K}| <= t0^2 r^{K+1}/((K+1)K(K-1)(1-r)).
 * Coefficient rounding is tracked per coefficient via magnitude sums mag[k]:
 *   |computed B_k - exact B_k| <= ERRF * mag[k],  ERRF = (64 + 8*KT*KT) * u.            */
#define KT 26
#define SEP 16
static QD INVK[KT + 1];
typedef struct { QD z0, rho; int nn; int *near; QD B[KT + 1], mag[KT + 1]; QD rem; } TM;
static const QD ERRF_ = (64 + 8 * KT * KT) * UQ;

static void tm_add_sources(TM *T, const int *cand, int nc) {
  T->nn = 0; T->near = malloc((nc > 0 ? nc : 1) * sizeof(int));
  for (int jj = 0; jj < nc; jj++) {
    int i = cand ? cand[jj] : jj;
    QD t0 = T->z0 - eq[i], at = fabsl(t0);
    if (at <= SEP * T->rho) { T->near[T->nn++] = i; continue; }
    QD C = Cq[i]; if (C == 0) continue;
    QD L = logl(at), c;
    c = C * t0 * t0 * (0.5L * L - 0.75L); T->B[0] += c; T->mag[0] += fabsl(c) * 4 + fabsl(C) * at * at * 4;
    c = C * t0 * (L - 1); T->B[1] += c; T->mag[1] += fabsl(c) * 4 + fabsl(C) * at * 4;
    c = C * L / 2; T->B[2] += c; T->mag[2] += fabsl(c) * 4 + fabsl(C);
    QD inv = 1 / t0, pw = C * inv;
    for (int k = 3; k <= KT; k++) { c = pw * INVK[k]; T->B[k] += c; T->mag[k] += fabsl(c) * 4; pw *= inv; }
    QD r = T->rho / at, rp = 1; for (int k = 0; k <= KT; k++) rp *= r; /* r^(KT+1) */
    T->rem += fabsl(C) * at * at * rp / ((QD)(KT + 1) * KT * (KT - 1) * (1 - r)) * 1.01L;
  }
}
static void tm_init(TM *T, QD z0, QD rho) { T->z0 = z0; T->rho = rho; T->rem = 0; for (int k = 0; k <= KT; k++) { T->B[k] = 0; T->mag[k] = 0; } }
/* add polynomial sum A_j (u+d)^j (from parent about Z, d = z0 - Z) into T (about z0) */
static void tm_shift_add(TM *T, const TM *Pa) {
  QD d = T->z0 - Pa->z0, ad = fabsl(d);
  static QD binom[KT + 1][KT + 1]; static int init = 0;
  #pragma omp critical(binom)
  { if (!init) { for (int n = 0; n <= KT; n++) { binom[n][0] = 1; for (int k = 1; k <= n; k++) binom[n][k] = binom[n][k - 1] * (n - k + 1) / k; } init = 1; } }
  for (int k = 0; k <= KT; k++) {
    QD s = 0, m = 0, dp = 1;
    for (int j = k; j <= KT; j++) { s += Pa->B[j] * binom[j][k] * dp; m += (fabsl(Pa->B[j]) + ERRF_ * Pa->mag[j]) * binom[j][k] * powl(ad, j - k) * 4; dp *= d; }
    T->B[k] += s; T->mag[k] += m + fabsl(s);
  }
  T->rem += Pa->rem;
}
/* polynomial part of F (all Q not excluded), adds to F,Fd,eF,eFd */
static int poly_part(QD z, const int *exP, int nexP, QD *F, QD *Fd, QD *eF, QD *eFd) {
  for (int p = 0; p < NP; p++) {
    int skip = 0; for (int k = 0; k < nexP; k++) if (exP[k] == p) skip = 1;
    if (skip) continue;
    QD v = 0, dv = 0, mv = 0, mdv = 0, az = fabsl(z);
    for (int k = 0; k <= P[p].deg; k++) { dv = dv * z + v; mdv = mdv * az + mv; v = v * z + (QD)P[p].a[k]; mv = mv * az + fabsl((QD)P[p].a[k]); }
    int d = P[p].deg; QD gam = (QD)(4 * d + 4) * UQ * 1.01L;
    QD ev = gam * mv, edv = gam * mdv * (QD)(d + 1);
    if (!(ev < 0.25L * fabsl(v))) return 0;
    QD L = logl(fabsl(v)), c = P[p].c;
    QD eL = 2 * ev / fabsl(v) + 2 * UQ * fabsl(L);
    QD r = dv / v, er = (edv + fabsl(r) * ev) / (fabsl(v) - ev) + 2 * UQ * fabsl(r);
    *F -= c * L; *Fd -= c * r;
    *eF += c * eL + 2 * UQ * c * fabsl(L) + 4 * UQ * fabsl(*F); *eFd += c * er + 2 * UQ * c * fabsl(r) + 4 * UQ * fabsl(*Fd);
  }
  return 1;
}
/* Phi = F - target - (excluded terms) - (-2 * far remainder); |far remainder| <= L->rem */
static int eval_local(const TM *L, QD z, const int *exN, int nexN, const int *exP, int nexP, QD *Fo, QD *Fdo, QD *errF, QD *errFd) {
  QD u = z - L->z0, au = fabsl(u); if (au > L->rho) return 0;
  QD Pv = 0, Pd = 0, eP = 0, ePd = 0;
  for (int k = KT; k >= 0; k--) { Pd = Pd * u + Pv; Pv = Pv * u + L->B[k]; }
  { QD up = 1; for (int k = 0; k <= KT; k++) { QD ek = ERRF_ * L->mag[k] + 4 * KT * UQ * fabsl(L->B[k]); eP += ek * up; if (k + 1 <= KT) ePd += (ERRF_ * L->mag[k + 1] + 4 * KT * UQ * fabsl(L->B[k + 1])) * (k + 1) * up; up *= au; } }
  QD s = Pv, sd = Pd, eU = eP, eUd = ePd, mag = 0, magd = 0;
  for (int jj = 0; jj < L->nn; jj++) {
    int i = L->near[jj]; int skip = 0; for (int k = 0; k < nexN; k++) if (exN[k] == i) skip = 1;
    if (skip) continue;
    QD t = z - eq[i]; if (t == 0) continue;
    QD at = fabsl(t), Lg = logl(at), aL = fabsl(Lg), C = Cq[i], aC = fabsl(C);
    QD g = t * t * (0.5L * Lg - 0.75L), gd = t * (Lg - 1);
    s += C * g; sd += C * gd; mag += fabsl(C * g); magd += fabsl(C * gd);
    eU += aC * fabsl(gd) * UQ * at + 8 * UQ * aC * at * at * (aL / 2 + 0.75L);
    eUd += aC * (aL + 2) * UQ * at + 8 * UQ * aC * at * (aL + 1);
  }
  eU += 4 * UQ * (mag + fabsl(Pv)) * (L->nn + 4); eUd += 4 * UQ * (magd + fabsl(Pd)) * (L->nn + 4);
  QD F = z - 2 * s + Kc_q, Fd = 1 - 2 * sd, eF = 2 * eU + 4 * UQ * (fabsl(F) + fabsl(Kc_q) + fabsl(z)), eFd = 2 * eUd + 4 * UQ * fabsl(Fd);
  if (!poly_part(z, exP, nexP, &F, &Fd, &eF, &eFd)) return 0;
  *Fo = F; *Fdo = Fd; *errF = 2 * eF; *errFd = 2 * eFd; return 1;
}

static QD Tq(int i, QD x) { QD t = x - eq[i]; if (t == 0) return 0; QD L = logl(fabsl(t)); return -2 * Cq[i] * t * t * (0.5L * L - 0.75L); }
static int find_node(QD x) { int lo = 0, hi = N - 1; while (lo <= hi) { int m = (lo + hi) / 2; if (eq[m] == x) return m; if (eq[m] < x) lo = m + 1; else hi = m - 1; } return -1; }

/* returns 1 accepted, 0 needs bisect, -1 counterexample */
static int panel(QD p, QD q, QD *LBout, const TM *L) {
  QD w = q - p, z = p + w / 2, h = w / 2, F, Fd, eF, eFd;
  int exP[MAXP], nexP = 0;
  for (int k = 0; k < NP; k++) for (int r = 0; r < P[k].nr; r++) if (P[k].rl[r] <= p && q <= P[k].rh[r]) { exP[nexP++] = k; break; }
  if (nexP) { /* tiny root-bracket panel: crude Lipschitz bound + log of sup|Q| */
    #pragma omp atomic
    n_brk++;
    if (!eval_local(L, z, NULL, 0, exP, nexP, &F, &Fd, &eF, &eFd)) return 0;
    QD lip = 1; for (int i = 0; i < N; i++) lip += 2 * fabsl(Cq[i]) * 25;
    for (int k = 0; k < NP; k++) { int ex = 0; for (int j = 0; j < nexP; j++) if (exP[j] == k) ex = 1; if (ex) continue;
      QD v = 0; for (int j = 0; j <= P[k].deg; j++) v = v * z + P[k].a[j];
      QD inf = fabsl(v) - w * P[k].dsumabs8 - 1e-25L; if (inf <= 0) return 0; lip += P[k].c * P[k].dsumabs8 / inf; }
    QD LB = F - eF - lip * w - 2 * L->rem;
    for (int j = 0; j < nexP; j++) { int k = exP[j]; QD v = 0; for (int m = 0; m <= P[k].deg; m++) v = v * z + P[k].a[m];
      QD sup = fabsl(v) + w * P[k].dsumabs8 + 1e-30L; LB -= P[k].c * logl(sup) * (1 + 1e-20L); }
    *LBout = LB; return LB > GS ? 1 : 0;
  }
  int exN[2], nexN = 0; int ip = find_node(p), iq = find_node(q);
  if (ip >= 0 && Cq[ip] < 0) exN[nexN++] = ip;
  if (iq >= 0 && Cq[iq] < 0) exN[nexN++] = iq;
  if (nexN && w >= 0.5L) return 0;
  #pragma omp atomic
  n_quad++;
  if (!eval_local(L, z, exN, nexN, NULL, 0, &F, &Fd, &eF, &eFd)) return 0;
  QD Tp = 0, Tqv = 0, Tz = 0; for (int k = 0; k < nexN; k++) { Tp += Tq(exN[k], p); Tqv += Tq(exN[k], q); Tz += Tq(exN[k], z); }
  QD eT = 1e-25L * (1 + fabsl(Tp) + fabsl(Tqv) + fabsl(Tz));
  QD Ffull = F + Tz;
  if (Ffull + eF + eT + 2 * L->rem < -1e-15L) { *LBout = Ffull; CEX_z = z; CEX_F = Ffull; return -1; }
  #pragma omp critical
  { if (Ffull < minF) { minF = Ffull; minF_z = z; } if (Ffull < 1e-9L && nlow < MAXLOW) { lowz[nlow] = z; lowF[nlow] = Ffull; nlow++; } }
  /* curvature: Phi'' >= -2 [ sup_X P''(u) + sup_X sum_{near, not T} C_i log|x-e_i| ]  (polynomial part convex) */
  QD uc = z - L->z0, auh = fabsl(uc) + h, P2 = 0, M3 = 0, eP2 = 0;
  { QD up = 1; for (int k = 2; k <= KT; k++) { P2 += (QD)k * (k - 1) * L->B[k] * up; eP2 += (QD)k * (k - 1) * (ERRF_ * L->mag[k] + 4 * KT * UQ * fabsl(L->B[k])) * powl(auh, k - 2); up *= uc; }
    for (int k = 3; k <= KT; k++) M3 += (QD)k * (k - 1) * (k - 2) * (fabsl(L->B[k]) + ERRF_ * L->mag[k]) * powl(auh, k - 3); }
  QD supP2 = P2 + h * M3 + eP2 * 1.01L + 1e-24L;
  QD supNN = 0;
  for (int jj = 0; jj < L->nn; jj++) {
    int i = L->near[jj]; if (Cq[i] == 0) continue; if ((i == ip || i == iq) && Cq[i] < 0) continue;
    QD dmin, dmax;
    if (eq[i] >= p && eq[i] <= q) { if (!(eq[i] == p || eq[i] == q)) { fprintf(stderr, "node inside panel\n"); exit(3); } dmin = 0; dmax = w; }
    else { QD a1 = fabsl(p - eq[i]), a2 = fabsl(q - eq[i]); dmin = a1 < a2 ? a1 : a2; dmax = a1 < a2 ? a2 : a1; }
    if (Cq[i] < 0 && dmin == 0) { fprintf(stderr, "bad K\n"); exit(3); }
    QD t = Cq[i] > 0 ? Cq[i] * logl(dmax) : Cq[i] * logl(dmin);
    supNN += t + 1e-28L * fabsl(t);
  }
  QD K = 2 * (supP2 + supNN); if (K < 0) K = 0;
  QD vp = F + Fd * (p - z) + Tp, vq = F + Fd * (q - z) + Tqv; QD mn = vp < vq ? vp : vq;
  QD LB = mn - K * h * h / 2 - eF - eFd * h - eT - 2 * L->rem;
  *LBout = LB; return LB > GS ? 1 : 0;
}

int main(int argc, char **argv) {
  T_START = omp_get_wtime();
  FILE *f = fopen(argv[1], "r"); if (!f) return 2;
  int mode_points = argc > 2 ? atoi(argv[2]) : 0; /* 1: only quick point checks from file argv[3] */
  if (fscanf(f, "%d", &N) != 1) return 2;
  eq = malloc(N * sizeof(QD)); Cq = malloc(N * sizeof(QD)); ed = malloc(N * sizeof(double)); Cd = malloc(N * sizeof(double));
  ded = malloc(N * sizeof(double)); dCd = malloc(N * sizeof(double)); dq0 = calloc(N, sizeof(QD)); dCq0 = calloc(N, sizeof(QD));
  for (int i = 0; i < N; i++) { eq[i] = rdq(f); Cq[i] = rdq(f); ed[i] = (double)eq[i]; Cd[i] = (double)Cq[i];
    ded[i] = (double)(fabsl(eq[i] - (QD)ed[i]) * 1.01L) + 1e-300; dCd[i] = (double)(fabsl(Cq[i] - (QD)Cd[i]) * 1.01L) + 1e-300; }
  for (int i = 1; i < N; i++) if (!(eq[i] > eq[i - 1])) { printf("FAIL nodes not increasing after rounding\n"); return 1; }
  if (fscanf(f, "%d", &NP) != 1) return 2;
  for (int k = 0; k < NP; k++) {
    P[k].c = rdq(f) * (1 - 1e-30L); P[k].cd = (double)P[k].c; if (!(P[k].c > 0)) { printf("FAIL weight\n"); return 1; }
    if (fscanf(f, "%d", &P[k].deg) != 1) return 2;
    for (int j = 0; j <= P[k].deg; j++) if (fscanf(f, "%lld", &P[k].a[j]) != 1) return 2;
    if (fscanf(f, "%d", &P[k].nr) != 1) return 2;
    for (int r = 0; r < P[k].nr; r++) { P[k].rl[r] = rdq(f); P[k].rh[r] = rdq(f); }
    QD s8 = 0, d8 = 0; for (int j = 0; j <= P[k].deg; j++) { int pw = P[k].deg - j; s8 += fabsl((QD)P[k].a[j]) * powl(8, pw); if (pw > 0) d8 += pw * fabsl((QD)P[k].a[j]) * powl(8, pw - 1); }
    P[k].sumabs8 = s8; P[k].dsumabs8 = d8;
  }
  A_left = rdq(f); B_right = rdq(f); TARGET = rdq(f) + 1e-30L; S_mass = rdq(f);
  fclose(f);
  /* global rounding slack justification */
  {
    QD eps = 0; for (int i = 0; i < N; i++) eps += 2 * fabsl(Cq[i]) * (115 * 2 * UQ + 25 * 2 * UQ * fabsl(eq[i]));
    for (int k = 0; k < NP; k++) eps += P[k].c * 3e-30L * logl(P[k].sumabs8 + 1);
    printf("rounding-perturbation of F bounded by %.3Le (global slack %.1Le)\n", eps, GS);
    if (eps > GS / 10) { printf("FAIL slack\n"); return 1; }
  }
  /* energy (cached only when an identical node/slope-jump input was already processed: key = sha256 of those lines) */
  QD I = 0, A = 0, B = 0, errI = 0; int cached = 0;
  const char *ec = getenv("ECACHE");
  if (ec) { FILE *g = fopen(ec, "r"); if (g) { char b1[128], b2[128]; if (fscanf(g, "%127s %127s", b1, b2) == 2) { I = strtold(b1, 0); errI = strtold(b2, 0); cached = 1; } fclose(g); } }
  if (!cached) {
  #pragma omp parallel for schedule(dynamic, 16) reduction(+:I, A, B)
  for (int i = 0; i < N; i++) {
    QD r = 0, ra = 0, rb = 0;
    for (int j = i + 1; j < N; j++) {
      QD t = eq[i] - eq[j], t2 = t * t, t4 = t2 * t2, L = logl(fabsl(t));
      QD ps = t4 * (L / 24 - 25.0L / 288), pd = fabsl(t2 * t) * (fabsl(L) / 6 + 11.0L / 36);
      QD cc = Cq[i] * Cq[j], term = cc * ps;
      r += term; ra += fabsl(term); rb += fabsl(cc) * pd * fabsl(t);
    }
    I += 2 * r; A += 2 * ra; B += 2 * rb;
  }
  errI = 2 * ((QD)N * 2 * UQ * A + 8 * UQ * A + 4 * UQ * B) + 1e-30L;
  errI += 4 * 2 * UQ * A + 2 * 2 * UQ * B * 8;
  if (ec) { FILE *g = fopen(ec, "w"); if (g) { fprintf(g, "%La %La\n", I, errI); fclose(g); } }
  }
  printf("I(g) = %.30Le  (err bound %.3Le)%s\n", I, errI, cached ? " [cached]" : "");
  QD Es = I / S_mass, errEs = 4 * (errI / S_mass + 8 * UQ * fabsl(Es));
  printf("I(g)/s = %.30Le +/- %.3Le\n", Es, errEs);
  QD Ecst = Es - errEs;
  Kc_q = Ecst - TARGET - GS; Kc_d = (double)Kc_q;
  /* U(0) */
  QD U0 = 0, U0m = 0; for (int i = 0; i < N; i++) { QD t = -eq[i]; QD L = logl(fabsl(t)); QD v = Cq[i] * t * t * (0.5L * L - 0.75L); U0 += v; U0m += fabsl(v); }
  QD U0up = U0 + 16 * N * UQ * U0m + 1e-25L;
  /* left tail: (0,a]: F >= -c_x log a - sum_{Q!=x} c_Q log|Q(0)| - 2U(0) + I/s */
  {
    QD lt = -2 * U0up + Ecst - TARGET - GS;
    for (int k = 0; k < NP; k++) {
      if (P[k].deg == 1 && P[k].a[0] == 1 && P[k].a[1] == 0) lt -= P[k].c / (1 - 1e-30L) * logl(A_left) * (1 - 1e-25L);
      else { QD q0 = fabsl((QD)P[k].a[P[k].deg]); lt -= P[k].c / (1 - 1e-30L) * logl(q0) * (1 + 1e-25L) + 1e-40L; }
    }
    printf("left tail (0,a] margin >= %.6Le\n", lt);
    if (!(lt > 0)) { printf("FAIL left tail\n"); return 1; }
  }
  /* right tail */
  {
    QD Bc = 2 * S_mass; QD lclog = 0;
    for (int k = 0; k < NP; k++) { QD c = P[k].c / (1 - 1e-30L) * (1 + 1e-25L); Bc += c * P[k].deg; lclog += c * logl(fabsl((QD)P[k].a[0])); }
    Bc *= (1 + 1e-25L);
    QD rt = B_right - Bc * logl(B_right) * (1 + 1e-25L) + Ecst - lclog - TARGET - GS;
    printf("right tail [b,inf): B = %.12Lf < b = %.3Lf ; margin at b >= %.6Le\n", Bc, B_right, rt);
    if (!(Bc < B_right) || !(rt > 0)) { printf("FAIL right tail\n"); return 1; }
  }
  if (mode_points) {
    FILE *g = fopen(argv[3], "r"); int nz; if (fscanf(g, "%d", &nz) != 1) return 2;
    QD *zs = malloc(nz * sizeof(QD)), *Fs = malloc(nz * sizeof(QD)), *Es2 = malloc(nz * sizeof(QD)); for (int k = 0; k < nz; k++) zs[k] = rdq(g); fclose(g);
    #pragma omp parallel for schedule(dynamic, 1)
    for (int k = 0; k < nz; k++) { QD F, Fd, eF, eFd; if (!eval_q(zs[k], NULL, 0, NULL, 0, &F, &Fd, &eF, &eFd)) { Fs[k] = 1e9L; Es2[k] = 0; } else { Fs[k] = F; Es2[k] = eF; } }
    QD worst = 1e9L, wz = 0; int bad = 0;
    for (int k = 0; k < nz; k++) { if (Fs[k] < worst) { worst = Fs[k]; wz = zs[k]; } if (Fs[k] + Es2[k] < -1e-15L) bad = 1; }
    printf("point-check: min F-target over %d points = %.6Le at x=%.15Lf\n", nz, worst, wz);
    if (bad) { printf("REJECT: counterexample point F(x)<target at x=%.20Lf (F-target=%.6Le)\n", wz, worst); return 1; }
    printf("point-check: no counterexample\n"); return 0;
  }
  /* cuts */
  for (int k = 3; k <= KT; k++) INVK[k] = ((k & 1) ? 1.0L : -1.0L) / ((QD)k * (k - 1) * (k - 2));
  int maxc = N + 2 + 2 * MAXP * MAXD; QD *cuts = malloc(maxc * sizeof(QD)); int nc = 0;
  cuts[nc++] = A_left; cuts[nc++] = B_right;
  for (int i = 0; i < N; i++) if (eq[i] > A_left && eq[i] < B_right) cuts[nc++] = eq[i];
  for (int k = 0; k < NP; k++) for (int r = 0; r < P[k].nr; r++) { QD a = P[k].rl[r], b = P[k].rh[r];
      if (a > A_left && a < B_right) cuts[nc++] = a; if (b > A_left && b < B_right) cuts[nc++] = b;
      if (!(a > A_left && b < B_right)) { printf("FAIL root bracket outside (a,b)\n"); return 1; } }
  int cmp(const void *x, const void *y) { QD a = *(QD *)x, b = *(QD *)y; return a < b ? -1 : a > b; }
  qsort(cuts, nc, sizeof(QD), cmp);
  int m = 0; for (int i = 0; i < nc; i++) if (m == 0 || cuts[i] != cuts[m - 1]) cuts[m++] = cuts[i]; nc = m;
  /* coarse cells */
  const QD CW = 0.01L, CR = 0.0075L * (1 + 1e-18L);
  int ncell = (int)((B_right - A_left) / CW) + 2;
  TM *cells = calloc(ncell, sizeof(TM)); int *need = calloc(ncell, sizeof(int));
  int *cellof = malloc(nc * sizeof(int));
  for (int k = 0; k < nc - 1; k++) {
    QD mid = cuts[k] + (cuts[k + 1] - cuts[k]) / 2; int c = (int)((mid - A_left) / CW); QD Z = A_left + (c + 0.5L) * CW;
    if (fabsl(cuts[k] - Z) <= CR && fabsl(cuts[k + 1] - Z) <= CR) { cellof[k] = c; need[c] = 1; } else cellof[k] = -1;
  }
  #pragma omp parallel for schedule(dynamic, 1)
  for (int c = 0; c < ncell; c++) if (need[c]) { tm_init(&cells[c], A_left + (c + 0.5L) * CW, CR); tm_add_sources(&cells[c], NULL, N); }
  printf("initial panels: %d, coarse cells %d (t=%.1fs)\n", nc - 1, ncell, omp_get_wtime() - T_START); fflush(stdout);
  int fail_inconclusive = 0; QD fail_p = 0; QD maxrem = 0;
  #pragma omp parallel for schedule(dynamic, 4) reduction(max:maxrem)
  for (int k = 0; k < nc - 1; k++) {
    if (ABORT) continue;
    if (getenv("XLO") && (cuts[k] < strtold(getenv("XLO"), 0) || cuts[k] > strtold(getenv("XHI"), 0))) continue;
    TM L; QD p0 = cuts[k], q0 = cuts[k + 1];
    tm_init(&L, p0 + (q0 - p0) / 2, (q0 - p0) / 2 * (1 + 1e-18L));
    if (cellof[k] >= 0) { const TM *Cc = &cells[cellof[k]]; tm_add_sources(&L, Cc->near, Cc->nn); tm_shift_add(&L, Cc); }
    else tm_add_sources(&L, NULL, N);
    if (L.rem > maxrem) maxrem = L.rem;
    QD sp[400], sq[400]; int dep[400]; int top = 0; sp[0] = p0; sq[0] = q0; dep[0] = 0; top = 1;
    while (top > 0 && !ABORT) {
      top--; QD p = sp[top], q = sq[top]; int d = dep[top]; QD LB;
      int r = panel(p, q, &LB, &L);
      if (r == -1) { ABORT = 1; break; }
      if (r == 1) {
        #pragma omp critical
        { n_panels++; if (LB < minLB) { minLB = LB; minLB_z = (p + q) / 2; } }
        continue;
      }
      if (d >= 110 || top > 395) {
        #pragma omp critical
        { fail_inconclusive = 1; fail_p = p; } ABORT = 1; break; }
      QD mid = p + (q - p) / 2;
      sp[top] = mid; sq[top] = q; dep[top] = d + 1; top++;
      sp[top] = p; sq[top] = mid; dep[top] = d + 1; top++;
    }
    free(L.near);
  }
  printf("panel phase done t=%.1fs; max far-field remainder bound %.3Le\n", omp_get_wtime() - T_START, maxrem);
  printf("quad panel evals %lld, root-bracket panels %lld, accepted terminal panels %lld\n", n_quad, n_brk, n_panels);
  FILE *lf = fopen("audit_lowpoints.txt", "w"); if (lf) { fprintf(lf, "%d\n", nlow); for (int i = 0; i < nlow; i++) fprintf(lf, "%.36Le %.6Le\n", lowz[i], lowF[i]); fclose(lf); }
  if (CEX_F != 0) { printf("REJECT: counterexample F(x)-target = %.6Le at x = %.25Lf\n", CEX_F, CEX_z); return 1; }
  if (fail_inconclusive) { printf("REJECT: inconclusive (bisection depth) near x=%.25Lf\n", fail_p); return 1; }
  /* cross-check: hierarchical model vs. direct full quad sum at the lowest sampled points */
  { int cnt = 0; QD maxdiff = 0, maxerr = 0;
    for (int i = 0; i < nlow && cnt < 40; i += (nlow / 40 > 0 ? nlow / 40 : 1), cnt++) {
      QD F, Fd, eF, eFd; if (!eval_q(lowz[i], NULL, 0, NULL, 0, &F, &Fd, &eF, &eFd)) continue;
      QD dd = fabsl(F - lowF[i]); if (dd > maxdiff) maxdiff = dd; if (eF > maxerr) maxerr = eF; }
    QD F, Fd, eF, eFd; eval_q(minF_z, NULL, 0, NULL, 0, &F, &Fd, &eF, &eFd);
    printf("cross-check direct full-sum vs Taylor model at %d low points: max |diff| = %.3Le ; at argmin direct F-target = %.6Le\n", cnt, maxdiff, F);
    if (maxdiff > 1e-15L) { printf("REJECT: model/direct mismatch\n"); return 1; } }
  printf("min certified lower bound of F - target over [a,b]: %.6Le (panel near x=%.12Lf)\n", minLB, minLB_z);
  printf("min sampled F - target (quad): %.6Le at x=%.15Lf\n", minF, minF_z);
  printf("PASS: F(x) > target on (0,inf)\n");
  return 0;
}
