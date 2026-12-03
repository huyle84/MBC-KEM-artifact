/* Constant-time prototype of the module-LWE bounded-collusion identity-based KEM (MBC-KEM).
 *
 * Same scheme, parameters, command line and output format as mbckem.c.  Every operation on
 * secret data (master seed, component keys, user keys, encryption secret, noise, session key)
 * runs without secret-dependent branches, memory indices or variable-time instructions:
 *
 *   - D_{Z,sigma} and D_{Z,r}: cumulative-distribution-table (CDT) sampler with 63-bit
 *     precision that always scans the whole table and always draws one 64-bit word.
 *   - D_{Z,theta} (wide encryption noise): iterated convolution of base samples,
 *     y <- k*y + z with z <- D_{Z,s_b}, as in Micciancio-Walter (CRYPTO 2017).  The base width
 *     s_b is chosen so that the output parameter is exactly theta = 2 r t, and every level
 *     satisfies s_b >= eta_eps(Z) sqrt(k^2+1) with eps = 2^-140.
 *   - Arithmetic: Barrett reduction (multiply-high) instead of '%', mask-based conditional
 *     subtractions, and a branch-free CRT and decoding.
 *   - Decaps returns only the key; the noise diagnostic is computed outside the timed call.
 *
 * Public data (A, U, identities, the Reed-Solomon support) is still handled with ordinary code.
 * Build with -DCT_CHECK to mark all secret randomness and the user key as undefined for
 * valgrind's memcheck (ct_check.sh): any branch or address that depends on them is reported.
 *
 * usage: mbckem_ct <name> d mp p k q sigma r t [threads] [trials]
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
#ifdef CT_CHECK
#include <valgrind/memcheck.h>
#define SECRET(p, n) VALGRIND_MAKE_MEM_UNDEFINED((p), (n))
#define PUBLIC(p, n) VALGRIND_MAKE_MEM_DEFINED((p), (n))
#else
#define SECRET(p, n) ((void)0)
#define PUBLIC(p, n) ((void)0)
#endif
#define NOINLINE __attribute__((noinline))

#define NN 256
typedef __int128 i128;
typedef unsigned __int128 u128;

/* ---------------- parameters ---------------- */
static int D, MP, P, K, L;           /* module rank, columns, RS prime, RS degree bound, L = P^2 */
static int64_t Q;                     /* modulus */
static double SIG, RR, TT, RENC;      /* component width, LWE width r, t, theta = 2 r t */

/* ---------------- constant-time helpers ---------------- */
/* x - m if x >= m, else x; requires 0 <= x < 2m < 2^63 */
static inline uint64_t csub(uint64_t x, uint64_t m) {
    int64_t t = (int64_t)x - (int64_t)m;
    return (uint64_t)(t + ((int64_t)m & (t >> 63)));
}
static inline uint64_t mulhi(uint64_t a, uint64_t b) { return (uint64_t)(((u128)a * b) >> 64); }

/* ---------------- NTT primes ---------------- */
#define P0 2013265921u
#define P1 1811939329u
#define P2 469762049u
static uint32_t psi_pow[3][NN], ipsi_pow[3][NN], w_tab[3][NN], iw_tab[3][NN], n_inv[3];
static const uint32_t PR[3] = {P0, P1, P2};
static uint64_t MU[3];                /* floor(2^64 / PR[c]) for Barrett reduction */

static uint32_t powmod(uint64_t b, uint64_t e, uint32_t m) {      /* public data only */
    uint64_t r = 1; b %= m;
    while (e) { if (e & 1) r = r * b % m; b = b * b % m; e >>= 1; }
    return (uint32_t)r;
}
static void ntt_init(void) {
    for (int c = 0; c < 3; c++) {
        uint32_t m = PR[c], g = 2, psi = 0;
        MU[c] = (uint64_t)(((u128)1 << 64) / m);
        for (;; g++) { psi = powmod(g, (m - 1) / 512, m); if (powmod(psi, 256, m) == m - 1) break; }
        uint32_t ipsi = powmod(psi, m - 2, m), w = (uint32_t)((uint64_t)psi * psi % m), iw = powmod(w, m - 2, m);
        uint64_t a = 1, b = 1;
        for (int i = 0; i < NN; i++) { psi_pow[c][i] = (uint32_t)a; ipsi_pow[c][i] = (uint32_t)b; a = a * psi % m; b = b * ipsi % m; }
        a = 1; b = 1;
        for (int i = 0; i < NN; i++) { w_tab[c][i] = (uint32_t)a; iw_tab[c][i] = (uint32_t)b; a = a * w % m; b = b * iw % m; }
        n_inv[c] = powmod(NN, m - 2, m);
    }
}
/* x mod PR[c] for any 64-bit x: x - floor(x*MU/2^64)*m lies in [0, 2m) */
static inline uint32_t modp(int c, uint64_t x) {
    uint64_t m = PR[c];
    return (uint32_t)csub(x - mulhi(x, MU[c]) * m, m);
}
static void ntt_core(int c, uint32_t *a, const uint32_t *tw) {
    /* bit reversal: data-independent permutation */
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
                a[i + j] = (uint32_t)csub((uint64_t)u + v, m);
                a[i + j + len / 2] = (uint32_t)csub((uint64_t)u + m - v, m);
            }
    }
}
/* forward negacyclic transform of a signed int64 polynomial; requires |x| < 2^40 */
static void ntt_fwd(const int64_t *x, uint32_t out[3][NN]) {
    for (int c = 0; c < 3; c++) {
        const int64_t off = (int64_t)PR[c] << 12;   /* > 2^40, a multiple of the prime */
        for (int i = 0; i < NN; i++) {
            uint32_t v = modp(c, (uint64_t)(x[i] + off));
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
/* ---------------- arithmetic modulo q (q < 2^39) ---------------- */
static uint64_t MUQ, R64Q, PPALLQ;    /* floor(2^64/q), 2^64 mod q, P0 P1 P2 mod q */
static uint64_t PP01; static u128 PPALL, PPHALF; static uint32_t inv0_1, inv01_2;
static inline uint64_t red64q(uint64_t x) {           /* x mod q for any 64-bit x */
    return csub(x - mulhi(x, MUQ) * (uint64_t)Q, (uint64_t)Q);
}
static inline uint64_t red128q(u128 v) {               /* v mod q for v < 2^92 */
    u128 t = (u128)(uint64_t)(v >> 64) * R64Q + red64q((uint64_t)v);     /* < 2^68 */
    uint64_t t2 = (uint64_t)(t >> 64) * R64Q + red64q((uint64_t)t);       /* < 2^44 */
    return red64q(t2);
}
static inline int64_t modq(int64_t x) {                 /* [0, q) for |x| < 2^46 */
    return (int64_t)red64q((uint64_t)(x + (Q << 8)));
}
static void crt_init(void) {
    inv0_1 = powmod(P0 % P1, P1 - 2, P1);
    uint32_t p01mod2 = (uint32_t)(((uint64_t)P0 * P1) % P2);
    inv01_2 = powmod(p01mod2, P2 - 2, P2);
    PP01 = (uint64_t)P0 * P1; PPALL = (u128)PP01 * P2; PPHALF = PPALL / 2;
    MUQ = (uint64_t)(((u128)1 << 64) / (uint64_t)Q);
    R64Q = (uint64_t)(((u128)1 << 64) % (uint64_t)Q);
    PPALLQ = (uint64_t)(PPALL % (u128)Q);
}
/* Garner CRT to [0, P0 P1 P2), centring, and reduction mod q, without branches or division */
static void crt_modq(uint32_t a[3][NN], int64_t *out) {
    for (int i = 0; i < NN; i++) {
        uint64_t x0 = a[0][i], x1 = a[1][i], x2 = a[2][i];
        uint64_t t1 = modp(1, csub(x1 + P1 - modp(1, x0), P1) * inv0_1);
        uint64_t v = x0 + (uint64_t)P0 * t1;                       /* < P0 P1 < 2^62 */
        uint64_t t2 = modp(2, csub(x2 + P2 - modp(2, v), P2) * inv01_2);
        u128 V = (u128)v + (u128)PP01 * t2;                         /* in [0, PPALL) */
        uint64_t neg = (uint64_t)((u128)((i128)PPHALF - (i128)V) >> 127);   /* 1 iff V > PPALL/2 */
        int64_t r = (int64_t)red128q(V) - (int64_t)(PPALLQ & (0 - neg));
        out[i] = r + (Q & (r >> 63));
    }
}
/* acc += a b (pointwise), in NTT domain */
static inline void pw_mac(uint32_t acc[3][NN], uint32_t a[3][NN], uint32_t b[3][NN]) {
    for (int c = 0; c < 3; c++)
        for (int i = 0; i < NN; i++)
            acc[c][i] = modp(c, (uint64_t)acc[c][i] + (uint64_t)a[c][i] * b[c][i]);
}

/* ---------------- randomness ---------------- */
typedef struct { uint8_t buf[1 << 16]; size_t pos, len; EVP_MD_CTX *ctx; uint8_t seed[48]; uint64_t blk; int secret; } prg_t;
static void prg_init(prg_t *g, const uint8_t seed[32], uint32_t dom, uint64_t idx) {
    memcpy(g->seed, seed, 32);
    memcpy(g->seed + 32, &dom, 4); memcpy(g->seed + 36, &idx, 8); memset(g->seed + 44, 0, 4);
    g->ctx = EVP_MD_CTX_new(); g->blk = 0; g->pos = g->len = 0; g->secret = 0;
}
static void prg_init_secret(prg_t *g, const uint8_t seed[32], uint32_t dom, uint64_t idx) {
    prg_init(g, seed, dom, idx); g->secret = 1;
}
static void prg_refill(prg_t *g) {
    uint8_t in[56]; memcpy(in, g->seed, 48); memcpy(in + 48, &g->blk, 8); g->blk++;
    EVP_DigestInit_ex(g->ctx, EVP_shake256(), NULL);
    EVP_DigestUpdate(g->ctx, in, sizeof in);
    EVP_DigestFinalXOF(g->ctx, g->buf, sizeof g->buf);
    g->pos = 0; g->len = sizeof g->buf;
    if (g->secret) SECRET(g->buf, sizeof g->buf);
}
/* the number of words drawn never depends on secret data, so the refill points are public */
static inline uint64_t prg_u64(prg_t *g) {
    if (g->pos + 8 > g->len) prg_refill(g);
    uint64_t v; memcpy(&v, g->buf + g->pos, 8); g->pos += 8; return v;
}
static void prg_free(prg_t *g) { EVP_MD_CTX_free(g->ctx); }

/* CDT sampler for D_{Z,s} (Gaussian parameter s, std s/sqrt(2 pi)), tail cut at 14 std.
 * cdt[x] = (2^63-1) - round((2^63-1) * Pr[|X| > x]); the tail mass is summed from the far end, so that
 * points whose mass is below 2^-64 get probability zero rather than a rounding remainder (this keeps the
 * Renyi divergence to D_{Z,s} small; see the paper, Appendix A). Entries are padded to a multiple of 8
 * with 2^63-1. */
typedef struct { int n, npad; double s; int64_t *cdt; } cdt_t;
static void cdt_init(cdt_t *t, double s) {
    double sd = s / sqrt(2 * M_PI); int n = (int)ceil(14 * sd) + 1, npad = (n + 7) & ~7;
    long double *w = malloc(sizeof(long double) * n), tot = 0;
    for (int x = 0; x < n; x++) { w[x] = expl(-M_PI * (long double)x * x / ((long double)s * s)); tot += (x ? 2 : 1) * w[x]; }
    t->n = n; t->npad = npad; t->s = s;
    t->cdt = aligned_alloc(64, sizeof(int64_t) * npad);
    long double tail = 0, top = 9223372036854775807.0L;
    for (int x = n - 1; x >= 0; x--) { t->cdt[x] = INT64_MAX - (int64_t)roundl(tail * top); tail += (x ? 2 : 1) * w[x] / tot; }
    for (int x = n - 1; x < npad; x++) t->cdt[x] = INT64_MAX;
    free(w);
}
/* one 64-bit word per sample: bit 0 is the sign, bits 1..63 the uniform value u in [0, 2^63).
 * |X| = #{x : cdt[x] < u}, counted over the whole table. */
static inline int64_t cdt_sample(const cdt_t *t, prg_t *g) {
    uint64_t r = prg_u64(g);
    int64_t u = (int64_t)(r >> 1), neg = -(int64_t)(r & 1), x = 0;
    const int64_t *c = t->cdt;
    for (int i = 0; i < t->npad; i++) x += (c[i] < u);
    return (x ^ neg) - neg;
}
/* Wide sampler for D_{Z,theta}: y_0 <- D_{Z,s_b}; y_{i+1} = k y_i + z_i with z_i <- D_{Z,s_b}.
 * By the convolution theorem (Peikert, CRYPTO 2010, Thm 3.1), each level is within statistical
 * distance O(eps) of D_{Z,w_{i+1}}, w_{i+1}^2 = k^2 w_i^2 + s_b^2, if s_b >= eta_eps(Z) sqrt(k^2+1).
 * s_b = theta / c_J makes the output parameter exactly theta. */
typedef struct { int k, J; cdt_t base; double eta; } wide_t;
static void wide_init(wide_t *w, double theta) {
    double eta = sqrt(log(2.0 * (1.0 + ldexp(1.0, 140))) / M_PI);      /* eta_eps(Z), eps = 2^-140 */
    double best = 1e300; int bk = 0, bJ = 0; double bsb = 0;
    for (int k = 2; k <= 8; k++) {
        double need = eta * sqrt((double)k * k + 1), c = 1; int J = 0;
        for (;;) { double cn = sqrt((double)k * k * c * c + 1); if (theta / cn < need) break; c = cn; J++; }
        double sb = theta / c; int n = (((int)ceil(14 * sb / sqrt(2 * M_PI)) + 1) + 7) & ~7;
        double cost = (J + 1) * (n + 160.0);       /* one SHAKE word costs about as much as scanning 160 entries */
        if (J > 0 && sb >= need && cost < best) { best = cost; bk = k; bJ = J; bsb = sb; }
    }
    w->k = bk; w->J = bJ; w->eta = eta; cdt_init(&w->base, bsb);
}
static inline int64_t wide_sample(const wide_t *w, prg_t *g) {
    int64_t y = cdt_sample(&w->base, g);
    for (int i = 0; i < w->J; i++) y = (int64_t)w->k * y + cdt_sample(&w->base, g);
    return y;
}

/* ---------------- scheme ---------------- */
static uint8_t SEED_A[32], MSK[32];
static uint32_t (*AH)[3][NN];      /* NTT(A), index j*MP + l */
static int64_t *U;                 /* U, index ((i*D + j) * NN) */
static cdt_t CDT_SIG, CDT_R;
static wide_t WIDE;

static NOINLINE void gen_A(void) {     /* public: rejection sampling from the public seed */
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
    prg_t g; prg_init_secret(&g, MSK, 2, (uint64_t)i);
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
    PUBLIC(U, sizeof(int64_t) * (size_t)L * D * NN);     /* U = A E is the public key */
}
/* Reed-Solomon support: identity -> k base-p digits -> polynomial f; S = {a*p + f(a)} (public) */
static NOINLINE void support(uint64_t id, int *S) {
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
static void target(uint64_t id, int64_t *u) {          /* public: sum of p public columns */
    int *S = malloc(sizeof(int) * P); support(id, S);
    memset(u, 0, sizeof(int64_t) * D * NN);
    for (int a = 0; a < P; a++) { const int64_t *col = U + (size_t)S[a] * D * NN; for (int x = 0; x < D * NN; x++) u[x] = (int64_t)csub((uint64_t)(u[x] + col[x]), (uint64_t)Q); }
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
        for (int i = 0; i < NN; i++) c1[(size_t)l * NN + i] = modq(c1[(size_t)l * NN + i] + wide_sample(&WIDE, g));
    }
    memset(acc, 0, sizeof acc);
    for (int j = 0; j < D; j++) { ntt_fwd(u + (size_t)j * NN, uh); pw_mac(acc, uh, sh[j]); }
    ntt_inv(acc); crt_modq(acc, c0);
    const int64_t half = Q / 2;
    for (int i = 0; i < NN; i++) {
        uint8_t bit = (uint8_t)(prg_u64(g) & 1); Kbits[i] = bit;
        c0[i] = modq(c0[i] + wide_sample(&WIDE, g) + (half & -(int64_t)bit));
    }
    free(u); free(sh);
}
/* Decaps: key bits only; v = noise + bit*floor(q/2), bit = [q/4 < v < q - q/4] without branches */
static void decaps(const int64_t *k, const int64_t *c1, const int64_t *c0, uint8_t *Kbits) {
    uint32_t acc[3][NN], a[3][NN], b[3][NN]; int64_t w[NN];
    memset(acc, 0, sizeof acc);
    for (int l = 0; l < MP; l++) { ntt_fwd(c1 + (size_t)l * NN, a); ntt_fwd(k + (size_t)l * NN, b); pw_mac(acc, a, b); }
    ntt_inv(acc); crt_modq(acc, w);
    const int64_t lo = Q / 4, hi = Q - Q / 4;
    for (int i = 0; i < NN; i++) {
        int64_t v = modq(c0[i] - w[i]);
        uint64_t above = (uint64_t)(lo - v) >> 63, below = (uint64_t)(v - hi) >> 63;
        Kbits[i] = (uint8_t)(above & below);
    }
}

#ifndef MBC_NO_MAIN
#ifndef CT_CHECK
/* ---------------- test harness (not part of the scheme; not timed) ---------------- */
/* largest |noise| of one decapsulation, for the correctness report */
static int64_t noise_diag(const int64_t *k, const int64_t *c1, const int64_t *c0) {
    uint32_t acc[3][NN], a[3][NN], b[3][NN]; int64_t w[NN], worst = 0;
    memset(acc, 0, sizeof acc);
    for (int l = 0; l < MP; l++) { ntt_fwd(c1 + (size_t)l * NN, a); ntt_fwd(k + (size_t)l * NN, b); pw_mac(acc, a, b); }
    ntt_inv(acc); crt_modq(acc, w);
    for (int i = 0; i < NN; i++) {
        int64_t v = modq(c0[i] - w[i]);
        int bit = (v > Q / 4 && v < Q - Q / 4);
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
#endif
static double now(void) { struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts); return ts.tv_sec + ts.tv_nsec * 1e-9; }
static int cmpd(const void *a, const void *b) { double x = *(double *)a, y = *(double *)b; return x < y ? -1 : x > y; }

int main(int argc, char **argv) {
    if (argc < 10) { fprintf(stderr, "usage: %s name d mp p k q sigma r t [threads] [trials]\n", argv[0]); return 1; }
    const char *name = argv[1];
    D = atoi(argv[2]); MP = atoi(argv[3]); P = atoi(argv[4]); K = atoi(argv[5]); Q = atoll(argv[6]);
    SIG = atof(argv[7]); RR = atof(argv[8]); TT = atof(argv[9]); RENC = 2 * RR * TT; L = P * P;
    int threads = argc > 10 ? atoi(argv[10]) : 1, trials = argc > 11 ? atoi(argv[11]) : 20;
    ntt_init(); crt_init(); cdt_init(&CDT_SIG, SIG); cdt_init(&CDT_R, RR); wide_init(&WIDE, RENC);
    if (getrandom(SEED_A, 32, 0) != 32 || getrandom(MSK, 32, 0) != 32) return 2;
    printf("== %s: N=256 d=%d m'=%d (n=%d, m=%d) p=%d k=%d L=%d q=%lld (log2 %.2f) sigma=%.0f r=%.0f t=%.0f R=%.0f threads=%d\n",
           name, D, MP, D * NN, MP * NN, P, K, L, (long long)Q, log2((double)Q), SIG, RR, TT, RENC, threads);
    printf("constant-time build: CDT tables of %d, %d entries (full scan); wide noise = %d levels of y <- %d y + z, z <- D(Z, %.4f) (%d entries); eta = %.3f\n",
           CDT_SIG.npad, CDT_R.npad, WIDE.J, WIDE.k, WIDE.base.s, WIDE.base.npad, WIDE.eta);
    double t0 = now(); setup(threads); double t_setup = now() - t0;
    printf("setup: %.2f s wall (%d threads)\n", t_setup, threads);
#ifndef CT_CHECK
    printf("schoolbook check of U entries: %s\n", (check_U(0, 0) && check_U(L - 1, D - 1) && check_U(L / 2, D / 2)) ? "ok" : "FAIL");
#endif
    prg_t g; uint8_t s0[32]; if (getrandom(s0, 32, 0) != 32) return 2; prg_init_secret(&g, s0, 9, 0);
    prg_t gid; uint8_t s1[32]; if (getrandom(s1, 32, 0) != 32) return 2; prg_init(&gid, s1, 10, 0);   /* public identities */
    int64_t *k = malloc(sizeof(int64_t) * MP * NN), *c1 = malloc(sizeof(int64_t) * MP * NN), c0[NN];
    uint8_t Ke[NN], Kd[NN];
    double *tk = malloc(sizeof(double) * trials), *te = malloc(sizeof(double) * trials), *td = malloc(sizeof(double) * trials);
    int fails = 0;
#ifndef CT_CHECK
    int64_t worst = 0; double knorm2max = 0;
#endif
    for (int tr = 0; tr < trials; tr++) {
        uint64_t id = prg_u64(&gid); if (K * log2(P) < 64) id %= (uint64_t)pow(P, K);
        t0 = now(); keygen(id, k); tk[tr] = now() - t0;
        t0 = now(); encaps(id, &g, Ke, c1, c0); te[tr] = now() - t0;
        PUBLIC(c1, sizeof(int64_t) * MP * NN); PUBLIC(c0, sizeof c0);        /* the ciphertext is public */
        t0 = now(); decaps(k, c1, c0, Kd); td[tr] = now() - t0;
        PUBLIC(Ke, NN); PUBLIC(Kd, NN);                                       /* declassify for the test */
        if (memcmp(Ke, Kd, NN)) fails++;
#ifndef CT_CHECK
        double kn = 0; for (int x = 0; x < MP * NN; x++) kn += (double)k[x] * k[x]; if (kn > knorm2max) knorm2max = kn;
        int64_t w = noise_diag(k, c1, c0); if (w > worst) worst = w;
#endif
    }
    qsort(tk, trials, sizeof(double), cmpd); qsort(te, trials, sizeof(double), cmpd); qsort(td, trials, sizeof(double), cmpd);
    printf("keygen (median of %d): %.2f ms\nencaps: %.2f ms\ndecaps: %.2f ms\n", trials, 1e3 * tk[trials / 2], 1e3 * te[trials / 2], 1e3 * td[trials / 2]);
#ifndef CT_CHECK
    printf("decapsulation failures: %d / %d (x256 bits); largest |noise| = 2^%.2f, threshold q/4 = 2^%.2f; max ||k|| = %.0f (beta = sqrt(p) sigma sqrt(m) = %.0f)\n",
           fails, trials, log2((double)worst), log2((double)Q / 4), sqrt(knorm2max), sqrt((double)P) * SIG * sqrt((double)MP * NN));
#else
    printf("decapsulation failures: %d / %d\n", fails, trials);
#endif
    return fails != 0;
}
#endif
