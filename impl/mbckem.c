/* Prototype of the module-LWE bounded-collusion identity-based KEM (MBC-KEM).
 * Research prototype: not constant time, not hardened.  The narrow Gaussians use a
 * 64-bit CDT sampler; the wide encryption noise uses a rounded continuous Gaussian.
 *
 * Ring R = Z[X]/(X^256+1).  Products are computed exactly over the integers with a
 * negacyclic NTT modulo three 31-bit primes and CRT, then reduced modulo q.
 *
 * usage: mbckem <name> d mp p k q sigma r t [threads] [trials]
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <sys/random.h>
#include <openssl/evp.h>
#ifdef _OPENMP
#include <omp.h>
#endif

#define NN 256
typedef __int128 i128;

/* ---------------- parameters ---------------- */
static int D, MP, P, K, L;           /* module rank, columns, RS prime, RS degree bound, L = P^2 */
static int64_t Q;                     /* modulus */
static double SIG, RR, TT, RENC;      /* component width, LWE width r, t, R = 2 r t */

/* ---------------- NTT primes ---------------- */
#define P0 2013265921u
#define P1 1811939329u
#define P2 469762049u
static uint32_t psi_pow[3][NN], ipsi_pow[3][NN], w_tab[3][NN], iw_tab[3][NN], n_inv[3];
static const uint32_t PR[3] = {P0, P1, P2};

static uint32_t powmod(uint64_t b, uint64_t e, uint32_t m) {
    uint64_t r = 1; b %= m;
    while (e) { if (e & 1) r = r * b % m; b = b * b % m; e >>= 1; }
    return (uint32_t)r;
}
static void ntt_init(void) {
    for (int c = 0; c < 3; c++) {
        uint32_t m = PR[c], g = 2, psi = 0;
        for (;; g++) { psi = powmod(g, (m - 1) / 512, m); if (powmod(psi, 256, m) == m - 1) break; }
        uint32_t ipsi = powmod(psi, m - 2, m), w = (uint32_t)((uint64_t)psi * psi % m), iw = powmod(w, m - 2, m);
        uint64_t a = 1, b = 1;
        for (int i = 0; i < NN; i++) { psi_pow[c][i] = (uint32_t)a; ipsi_pow[c][i] = (uint32_t)b; a = a * psi % m; b = b * ipsi % m; }
        a = 1; b = 1;
        for (int i = 0; i < NN; i++) { w_tab[c][i] = (uint32_t)a; iw_tab[c][i] = (uint32_t)b; a = a * w % m; b = b * iw % m; }
        n_inv[c] = powmod(NN, m - 2, m);
    }
}
static inline uint32_t modp(int c, uint64_t x) {
    switch (c) { case 0: return x % P0; case 1: return x % P1; default: return x % P2; }
}
static void ntt_core(int c, uint32_t *a, const uint32_t *tw) {
    /* bit reversal */
    for (int i = 1, j = 0; i < NN; i++) {
        int bit = NN >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) { uint32_t t = a[i]; a[i] = a[j]; a[j] = t; }
    }
    uint32_t m = PR[c];
    for (int len = 2; len <= NN; len <<= 1) {
        int step = NN / len;
        for (int i = 0; i < NN; i += len)
            for (int j = 0; j < len / 2; j++) {
                uint32_t u = a[i + j];
                uint32_t v = modp(c, (uint64_t)a[i + j + len / 2] * tw[j * step]);
                uint32_t s = u + v; if (s >= m) s -= m;
                uint32_t dd = u >= v ? u - v : u + m - v;
                a[i + j] = s; a[i + j + len / 2] = dd;
            }
    }
}
/* forward negacyclic transform of a signed int64 polynomial (|x| < 2^62) */
static void ntt_fwd(const int64_t *x, uint32_t out[3][NN]) {
    for (int c = 0; c < 3; c++) {
        uint32_t m = PR[c];
        for (int i = 0; i < NN; i++) {
            int64_t v = x[i] % (int64_t)m; if (v < 0) v += m;
            out[c][i] = modp(c, (uint64_t)v * psi_pow[c][i]);
        }
        ntt_core(c, out[c], w_tab[c]);
    }
}
static void ntt_inv(uint32_t a[3][NN]) {
    for (int c = 0; c < 3; c++) {
        ntt_core(c, a[c], iw_tab[c]);
        for (int i = 0; i < NN; i++)
            a[c][i] = modp(c, (uint64_t)modp(c, (uint64_t)a[c][i] * n_inv[c]) * ipsi_pow[c][i]);
    }
}
/* CRT to a centred integer, then reduce mod Q into [0, Q) */
static i128 PP01, PPALL; static uint32_t inv0_1, inv01_2;
static void crt_init(void) {
    inv0_1 = powmod(P0 % P1, P1 - 2, P1);
    uint32_t p01mod2 = (uint32_t)(((uint64_t)P0 * P1) % P2);
    inv01_2 = powmod(p01mod2, P2 - 2, P2);
    PP01 = (i128)P0 * P1; PPALL = PP01 * P2;
}
static void crt_modq(uint32_t a[3][NN], int64_t *out) {
    for (int i = 0; i < NN; i++) {
        uint64_t x0 = a[0][i], x1 = a[1][i], x2 = a[2][i];
        uint64_t t1 = ((x1 + P1 - x0 % P1) % P1) * inv0_1 % P1;
        i128 v = (i128)x0 + (i128)P0 * t1;                 /* < P0 P1 */
        uint64_t vm2 = (uint64_t)(v % P2);
        uint64_t t2 = ((x2 + P2 - vm2) % P2) * inv01_2 % P2;
        v += PP01 * t2;                                    /* in [0, PPALL) */
        if (v > PPALL / 2) v -= PPALL;
        int64_t r = (int64_t)(v % Q); if (r < 0) r += Q;
        out[i] = r;
    }
}
/* acc += a (pointwise), in NTT domain */
static inline void pw_mac(uint32_t acc[3][NN], uint32_t a[3][NN], uint32_t b[3][NN]) {
    for (int c = 0; c < 3; c++)
        for (int i = 0; i < NN; i++)
            acc[c][i] = modp(c, (uint64_t)acc[c][i] + (uint64_t)a[c][i] * b[c][i]);
}

/* ---------------- randomness ---------------- */
typedef struct { uint8_t buf[1 << 16]; size_t pos, len; EVP_MD_CTX *ctx; uint8_t seed[48]; uint64_t blk; } prg_t;
static void prg_init(prg_t *g, const uint8_t seed[32], uint32_t dom, uint64_t idx) {
    memcpy(g->seed, seed, 32);
    memcpy(g->seed + 32, &dom, 4); memcpy(g->seed + 36, &idx, 8); memset(g->seed + 44, 0, 4);
    g->ctx = EVP_MD_CTX_new(); g->blk = 0; g->pos = g->len = 0;
}
static void prg_refill(prg_t *g) {
    uint8_t in[56]; memcpy(in, g->seed, 48); memcpy(in + 48, &g->blk, 8); g->blk++;
    EVP_DigestInit_ex(g->ctx, EVP_shake256(), NULL);
    EVP_DigestUpdate(g->ctx, in, sizeof in);
    EVP_DigestFinalXOF(g->ctx, g->buf, sizeof g->buf);
    g->pos = 0; g->len = sizeof g->buf;
}
static inline uint64_t prg_u64(prg_t *g) {
    if (g->pos + 8 > g->len) prg_refill(g);
    uint64_t v; memcpy(&v, g->buf + g->pos, 8); g->pos += 8; return v;
}
static void prg_free(prg_t *g) { EVP_MD_CTX_free(g->ctx); }

/* CDT sampler for D_{Z,s} (Gaussian parameter s, std s/sqrt(2 pi)), tail cut at 14 std */
typedef struct { int n; uint64_t *cdt; } cdt_t;
static void cdt_init(cdt_t *t, double s) {
    double sd = s / sqrt(2 * M_PI); int n = (int)ceil(14 * sd) + 1;
    long double *w = malloc(sizeof(long double) * n), tot = 0;
    for (int x = 0; x < n; x++) { w[x] = expl(-M_PI * (long double)x * x / ((long double)s * s)); tot += (x ? 2 : 1) * w[x]; }
    t->n = n; t->cdt = malloc(sizeof(uint64_t) * n);
    long double acc = 0;
    for (int x = 0; x < n; x++) { acc += (x ? 2 : 1) * w[x] / tot; long double v = acc * 18446744073709551615.0L; t->cdt[x] = v >= 18446744073709551615.0L ? UINT64_MAX : (uint64_t)v; }
    t->cdt[n - 1] = UINT64_MAX; free(w);
}
static inline int64_t cdt_sample(const cdt_t *t, prg_t *g) {
    uint64_t u = prg_u64(g); int x = 0;
    while (u > t->cdt[x]) x++;
    if (x == 0) return 0;
    return (prg_u64(g) & 1) ? x : -x;
}
static inline int64_t wide_sample(double s, prg_t *g) {   /* rounded continuous Gaussian, parameter s */
    double u1 = ((prg_u64(g) >> 11) + 1) * (1.0 / 9007199254740993.0), u2 = (prg_u64(g) >> 11) * (1.0 / 9007199254740992.0);
    double z = sqrt(-2 * log(u1)) * cos(2 * M_PI * u2);
    return (int64_t)llround(z * s / sqrt(2 * M_PI));
}

/* ---------------- scheme ---------------- */
static uint8_t SEED_A[32], MSK[32];
static uint32_t (*AH)[3][NN];      /* NTT(A), index j*MP + l */
static int64_t *U;                 /* U, index ((i*D + j) * NN) */
static cdt_t CDT_SIG, CDT_R;

static int64_t modq(int64_t x) { int64_t r = x % Q; return r < 0 ? r + Q : r; }

static void gen_A(void) {
    prg_t g; prg_init(&g, SEED_A, 1, 0);
    int64_t tmp[NN];
    uint64_t lim = UINT64_MAX - UINT64_MAX % (uint64_t)Q;
    for (int j = 0; j < D; j++)
        for (int l = 0; l < MP; l++) {
            for (int i = 0; i < NN; i++) { uint64_t v; do v = prg_u64(&g); while (v >= lim); tmp[i] = (int64_t)(v % (uint64_t)Q); }
            ntt_fwd(tmp, AH[j * MP + l]);
        }
    prg_free(&g);
}
/* component key e_i (MP ring elements) regenerated from the master seed */
static void gen_component(int i, int64_t *e) {
    prg_t g; prg_init(&g, MSK, 2, (uint64_t)i);
    for (int x = 0; x < MP * NN; x++) e[x] = cdt_sample(&CDT_SIG, &g);
    prg_free(&g);
}
static void setup(int threads) {
    AH = malloc(sizeof(*AH) * (size_t)D * MP);
    U = malloc(sizeof(int64_t) * (size_t)L * D * NN);
    gen_A();
#pragma omp parallel num_threads(threads)
    {
        int64_t *e = malloc(sizeof(int64_t) * MP * NN);
        uint32_t (*eh)[3][NN] = malloc(sizeof(*eh) * MP);
        uint32_t acc[3][NN];
#pragma omp for schedule(dynamic, 16)
        for (int i = 0; i < L; i++) {
            gen_component(i, e);
            for (int l = 0; l < MP; l++) ntt_fwd(e + (size_t)l * NN, eh[l]);
            for (int j = 0; j < D; j++) {
                memset(acc, 0, sizeof acc);
                for (int l = 0; l < MP; l++) pw_mac(acc, AH[j * MP + l], eh[l]);
                ntt_inv(acc);
                crt_modq(acc, U + ((size_t)i * D + j) * NN);
            }
        }
        free(e); free(eh);
    }
}
/* Reed-Solomon support: identity -> k base-p digits -> polynomial f; S = {a*p + f(a)} */
static void support(uint64_t id, int *S) {
    int c[64]; for (int j = 0; j < K; j++) { c[j] = (int)(id % P); id /= P; }
    for (int a = 0; a < P; a++) {
        int64_t v = 0; for (int j = K - 1; j >= 0; j--) v = (v * a + c[j]) % P;
        S[a] = a * P + (int)v;
    }
}
static void keygen(uint64_t id, int64_t *k) {
    int *S = malloc(sizeof(int) * P); support(id, S);
    int64_t *e = malloc(sizeof(int64_t) * MP * NN);
    memset(k, 0, sizeof(int64_t) * MP * NN);
    for (int a = 0; a < P; a++) { gen_component(S[a], e); for (int x = 0; x < MP * NN; x++) k[x] += e[x]; }
    free(e); free(S);
}
static void target(uint64_t id, int64_t *u) {
    int *S = malloc(sizeof(int) * P); support(id, S);
    memset(u, 0, sizeof(int64_t) * D * NN);
    for (int a = 0; a < P; a++) { const int64_t *col = U + (size_t)S[a] * D * NN; for (int x = 0; x < D * NN; x++) { u[x] += col[x]; if (u[x] >= Q) u[x] -= Q; } }
    free(S);
}
/* Encaps: returns key bits Kbits[NN], ciphertext c1 (MP*NN), c0 (NN) */
static void encaps(uint64_t id, prg_t *g, uint8_t *Kbits, int64_t *c1, int64_t *c0) {
    int64_t *u = malloc(sizeof(int64_t) * D * NN), s[NN];
    uint32_t (*sh)[3][NN] = malloc(sizeof(*sh) * D), acc[3][NN], uh[3][NN];
    target(id, u);
    for (int j = 0; j < D; j++) { for (int i = 0; i < NN; i++) s[i] = cdt_sample(&CDT_R, g); ntt_fwd(s, sh[j]); }
    for (int l = 0; l < MP; l++) {
        memset(acc, 0, sizeof acc);
        for (int j = 0; j < D; j++) pw_mac(acc, AH[j * MP + l], sh[j]);
        ntt_inv(acc); crt_modq(acc, c1 + (size_t)l * NN);
        for (int i = 0; i < NN; i++) c1[(size_t)l * NN + i] = modq(c1[(size_t)l * NN + i] + wide_sample(RENC, g));
    }
    memset(acc, 0, sizeof acc);
    for (int j = 0; j < D; j++) { ntt_fwd(u + (size_t)j * NN, uh); pw_mac(acc, uh, sh[j]); }
    ntt_inv(acc); crt_modq(acc, c0);
    for (int i = 0; i < NN; i++) { Kbits[i] = prg_u64(g) & 1; c0[i] = modq(c0[i] + wide_sample(RENC, g) + (Kbits[i] ? Q / 2 : 0)); }
    free(u); free(sh);
}
static int64_t decaps(const int64_t *k, const int64_t *c1, const int64_t *c0, uint8_t *Kbits) {
    uint32_t acc[3][NN], a[3][NN], b[3][NN]; int64_t w[NN], worst = 0;
    memset(acc, 0, sizeof acc);
    for (int l = 0; l < MP; l++) { ntt_fwd(c1 + (size_t)l * NN, a); ntt_fwd(k + (size_t)l * NN, b); pw_mac(acc, a, b); }
    ntt_inv(acc); crt_modq(acc, w);
    for (int i = 0; i < NN; i++) {
        int64_t v = modq(c0[i] - w[i]);              /* = noise + bit*floor(q/2) */
        int bit = (v > Q / 4 && v < Q - Q / 4);
        Kbits[i] = bit;
        int64_t noise = bit ? v - Q / 2 : (v > Q / 2 ? v - Q : v);
        if (llabs(noise) > worst) worst = llabs(noise);
    }
    return worst;
}
/* schoolbook check of one U entry */
static int check_U(int i, int j) {
    int64_t *e = malloc(sizeof(int64_t) * MP * NN); gen_component(i, e);
    prg_t g; prg_init(&g, SEED_A, 1, 0);
    uint64_t lim = UINT64_MAX - UINT64_MAX % (uint64_t)Q;
    i128 res[NN]; memset(res, 0, sizeof res);
    int64_t a[NN];
    for (int jj = 0; jj < D; jj++)
        for (int l = 0; l < MP; l++) {
            for (int x = 0; x < NN; x++) { uint64_t v; do v = prg_u64(&g); while (v >= lim); a[x] = (int64_t)(v % (uint64_t)Q); }
            if (jj != j) continue;
            const int64_t *el = e + (size_t)l * NN;
            for (int x = 0; x < NN; x++) for (int y = 0; y < NN; y++) {
                i128 pr = (i128)a[x] * el[y];
                if (x + y < NN) res[x + y] += pr; else res[x + y - NN] -= pr;
            }
        }
    prg_free(&g);
    int ok = 1;
    for (int x = 0; x < NN; x++) { int64_t r = (int64_t)(res[x] % Q); if (r < 0) r += Q; if (r != U[((size_t)i * D + j) * NN + x]) ok = 0; }
    free(e); return ok;
}
static double now(void) { struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts); return ts.tv_sec + ts.tv_nsec * 1e-9; }
static int cmpd(const void *a, const void *b) { double x = *(double *)a, y = *(double *)b; return x < y ? -1 : x > y; }

int main(int argc, char **argv) {
    if (argc < 10) { fprintf(stderr, "usage: %s name d mp p k q sigma r t [threads] [trials]\n", argv[0]); return 1; }
    const char *name = argv[1];
    D = atoi(argv[2]); MP = atoi(argv[3]); P = atoi(argv[4]); K = atoi(argv[5]); Q = atoll(argv[6]);
    SIG = atof(argv[7]); RR = atof(argv[8]); TT = atof(argv[9]); RENC = 2 * RR * TT; L = P * P;
    int threads = argc > 10 ? atoi(argv[10]) : 1, trials = argc > 11 ? atoi(argv[11]) : 20;
    ntt_init(); crt_init(); cdt_init(&CDT_SIG, SIG); cdt_init(&CDT_R, RR);
    if (getrandom(SEED_A, 32, 0) != 32 || getrandom(MSK, 32, 0) != 32) return 2;
    printf("== %s: N=256 d=%d m'=%d (n=%d, m=%d) p=%d k=%d L=%d q=%lld (log2 %.2f) sigma=%.0f r=%.0f t=%.0f R=%.0f threads=%d\n",
           name, D, MP, D * NN, MP * NN, P, K, L, (long long)Q, log2((double)Q), SIG, RR, TT, RENC, threads);
    double t0 = now(); setup(threads); double t_setup = now() - t0;
    printf("setup: %.2f s wall (%d threads)\n", t_setup, threads);
    printf("schoolbook check of U entries: %s\n", (check_U(0, 0) && check_U(L - 1, D - 1) && check_U(L / 2, D / 2)) ? "ok" : "FAIL");
    prg_t g; uint8_t s0[32]; if (getrandom(s0, 32, 0) != 32) return 2; prg_init(&g, s0, 9, 0);
    int64_t *k = malloc(sizeof(int64_t) * MP * NN), *c1 = malloc(sizeof(int64_t) * MP * NN), c0[NN];
    uint8_t Ke[NN], Kd[NN];
    double *tk = malloc(sizeof(double) * trials), *te = malloc(sizeof(double) * trials), *td = malloc(sizeof(double) * trials);
    int fails = 0; int64_t worst = 0; double knorm2max = 0;
    for (int tr = 0; tr < trials; tr++) {
        uint64_t id = prg_u64(&g); if (K * log2(P) < 64) id %= (uint64_t)pow(P, K);
        t0 = now(); keygen(id, k); tk[tr] = now() - t0;
        double kn = 0; for (int x = 0; x < MP * NN; x++) kn += (double)k[x] * k[x]; if (kn > knorm2max) knorm2max = kn;
        t0 = now(); encaps(id, &g, Ke, c1, c0); te[tr] = now() - t0;
        t0 = now(); int64_t w = decaps(k, c1, c0, Kd); td[tr] = now() - t0;
        if (w > worst) worst = w;
        if (memcmp(Ke, Kd, NN)) fails++;
    }
    qsort(tk, trials, sizeof(double), cmpd); qsort(te, trials, sizeof(double), cmpd); qsort(td, trials, sizeof(double), cmpd);
    printf("keygen (median of %d): %.2f ms\nencaps: %.2f ms\ndecaps: %.2f ms\n", trials, 1e3 * tk[trials / 2], 1e3 * te[trials / 2], 1e3 * td[trials / 2]);
    printf("decapsulation failures: %d / %d (x256 bits); largest |noise| = 2^%.2f, threshold q/4 = 2^%.2f; max ||k|| = %.0f (beta = sqrt(p) sigma sqrt(m) = %.0f)\n",
           fails, trials, log2((double)worst), log2((double)Q / 4), sqrt(knorm2max), sqrt((double)P) * SIG * sqrt((double)MP * NN));
    return fails != 0;
}
