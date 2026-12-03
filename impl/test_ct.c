/* Unit tests for mbckem_ct.c: constant-time arithmetic against the original '%'-based code,
 * ring products against schoolbook multiplication, and both samplers against D_{Z,s}. */
#define MBC_NO_MAIN
#include "mbckem_ct.c"

static uint64_t rs = 0x9E3779B97F4A7C15ull;
static uint64_t rnd(void) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return rs; }

/* original reference code from mbckem.c */
static uint32_t modp_ref(int c, uint64_t x) { return (uint32_t)(x % PR[c]); }
static int64_t modq_ref(int64_t x) { int64_t r = x % Q; return r < 0 ? r + Q : r; }
static void crt_ref(uint32_t a[3][NN], int64_t *out) {
    i128 PP01r = (i128)P0 * P1, PPALLr = PP01r * P2;
    for (int i = 0; i < NN; i++) {
        uint64_t x0 = a[0][i], x1 = a[1][i], x2 = a[2][i];
        uint64_t t1 = ((x1 + P1 - x0 % P1) % P1) * inv0_1 % P1;
        i128 v = (i128)x0 + (i128)P0 * t1;
        uint64_t vm2 = (uint64_t)(v % P2);
        uint64_t t2 = ((x2 + P2 - vm2) % P2) * inv01_2 % P2;
        v += PP01r * t2;
        if (v > PPALLr / 2) v -= PPALLr;
        int64_t r = (int64_t)(v % Q); if (r < 0) r += Q;
        out[i] = r;
    }
}
static int fail = 0;
#define CHECK(cond, ...) do { if (!(cond)) { fail++; if (fail < 10) printf("FAIL: " __VA_ARGS__); } } while (0)

static void test_arith(int64_t q) {
    Q = q; crt_init();
    long n = 0;
    uint64_t edge[] = {0, 1, 2, P2 - 1, P2, P1, P0, (uint64_t)P0 * 2, UINT64_MAX, UINT64_MAX - 1, 1ull << 63, (1ull << 62) - 1};
    for (int c = 0; c < 3; c++) for (unsigned e = 0; e < sizeof edge / 8; e++) CHECK(modp(c, edge[e]) == modp_ref(c, edge[e]), "modp edge %d %llu\n", c, (unsigned long long)edge[e]);
    for (long i = 0; i < 20000000; i++) {
        uint64_t x = rnd(); int c = i % 3;
        if (i & 1) x >>= (rnd() % 64);
        CHECK(modp(c, x) == modp_ref(c, x), "modp %d %llu\n", c, (unsigned long long)x);
        CHECK(red64q(x) == x % (uint64_t)Q, "red64q %llu\n", (unsigned long long)x);
        u128 V = ((u128)(rnd() >> 36) << 64) | rnd();                 /* < 2^92 */
        CHECK(red128q(V) == (uint64_t)(V % (u128)Q), "red128q\n");
        int64_t y = (int64_t)(rnd() >> 19) - (int64_t)(1ull << 44);    /* |y| < 2^45 */
        CHECK(modq(y) == modq_ref(y), "modq %lld\n", (long long)y);
        n++;
    }
    for (int t = 0; t < 20000; t++) {
        uint32_t a[3][NN]; int64_t o1[NN], o2[NN];
        for (int c = 0; c < 3; c++) for (int i = 0; i < NN; i++) a[c][i] = (uint32_t)(rnd() % PR[c]);
        if (t < 3) for (int c = 0; c < 3; c++) for (int i = 0; i < NN; i++) a[c][i] = t == 0 ? 0 : t == 1 ? PR[c] - 1 : (uint32_t)(i & 1);
        crt_modq(a, o1); crt_ref(a, o2);
        CHECK(!memcmp(o1, o2, sizeof o1), "crt q=%lld t=%d\n", (long long)q, t);
    }
    printf("q=%lld: modp/red64q/red128q/modq on %ld inputs, CRT on 20000 vectors: %s\n", (long long)q, n, fail ? "FAIL" : "ok");
}
/* ring product in R_q via NTT/CRT against schoolbook, with |a| < q (c1-like) and small b (key-like) */
static void test_ring(void) {
    int bad = 0;
    for (int t = 0; t < 200; t++) {
        int64_t a[NN], b[NN], out[NN]; i128 res[NN] = {0};
        for (int i = 0; i < NN; i++) { a[i] = (int64_t)(rnd() % (uint64_t)Q) - (t & 1 ? Q / 2 : 0); b[i] = (int64_t)(rnd() % 60001) - 30000; }
        uint32_t ah[3][NN], bh[3][NN], acc[3][NN]; memset(acc, 0, sizeof acc);
        ntt_fwd(a, ah); ntt_fwd(b, bh); pw_mac(acc, ah, bh); ntt_inv(acc); crt_modq(acc, out);
        for (int x = 0; x < NN; x++) for (int y = 0; y < NN; y++) { i128 p = (i128)a[x] * b[y]; if (x + y < NN) res[x + y] += p; else res[x + y - NN] -= p; }
        for (int x = 0; x < NN; x++) { int64_t r = (int64_t)(res[x] % Q); if (r < 0) r += Q; if (r != out[x]) bad++; }
    }
    CHECK(!bad, "ring products: %d wrong coefficients\n", bad);
    printf("ring products (200 random pairs) against schoolbook: %s\n", bad ? "FAIL" : "ok");
}
/* chi-square of the CDT sampler against D_{Z,s} (bins |x| = 0..n-1 merged at the tails) */
static void test_cdt(double s, long N) {
    cdt_t t; cdt_init(&t, s);
    uint8_t seed[32] = {1}; prg_t g; prg_init(&g, seed, 77, (uint64_t)s);
    int n = t.n; long *h = calloc(2 * n + 1, sizeof(long)); double mean = 0, var = 0;
    for (long i = 0; i < N; i++) { int64_t x = cdt_sample(&t, &g); h[x + n]++; mean += x; var += (double)x * x; }
    mean /= N; var = var / N - mean * mean;
    long double tot = 0; for (int x = -n + 1; x < n; x++) tot += expl(-M_PI * (long double)x * x / ((long double)s * s));
    double chi = 0, e_acc = 0, o_acc = 0; int df = 0;
    for (int x = -n + 1; x < n; x++) {
        double e = (double)(N * expl(-M_PI * (long double)x * x / ((long double)s * s)) / tot);
        e_acc += e; o_acc += h[x + n];
        if (e_acc >= 20) { chi += (o_acc - e_acc) * (o_acc - e_acc) / e_acc; df++; e_acc = o_acc = 0; }
    }
    double sd2 = s * s / (2 * M_PI);
    printf("CDT s=%-7.3f n=%3d: mean %+.4f, variance %.4f (expected %.4f), chi2 = %.1f on %d bins\n", s, n, mean, var, sd2, chi, df - 1);
    prg_free(&g); free(h);
}
/* wide sampler: compare against D_{Z,theta} in bins of width ~theta/40 over +-5 std */
static void test_wide(double theta, long N) {
    wide_t w; wide_init(&w, theta);
    uint8_t seed[32] = {2}; prg_t g; prg_init(&g, seed, 78, (uint64_t)theta);
    double sd = theta / sqrt(2 * M_PI); int B = 400; double bw = 10 * sd / B;
    long *h = calloc(B + 2, sizeof(long)); double mean = 0, var = 0, m4 = 0;
    for (long i = 0; i < N; i++) {
        int64_t x = wide_sample(&w, &g); mean += x; var += (double)x * x; m4 += (double)x * x * (double)x * x;
        double z = x + 5 * sd; int b = z < 0 ? 0 : z >= 10 * sd ? B + 1 : 1 + (int)(z / bw); h[b]++;
    }
    mean /= N; var /= N; m4 /= N;
    double chi = 0; int df = 0, b0 = 0; double e_acc = 0, o_acc = 0;
    for (int b = 1; b <= B; b++) {
        double lo = -5 * sd + (b - 1) * bw, hi = lo + bw;
        double e = N * 0.5 * (erf(hi / (sd * sqrt(2))) - erf(lo / (sd * sqrt(2))));
        e_acc += e; o_acc += h[b];
        if (e_acc >= 50) { chi += (o_acc - e_acc) * (o_acc - e_acc) / e_acc; df++; e_acc = o_acc = 0; }
    }
    (void)b0;
    printf("wide theta=%.0f (k=%d, J=%d, s_b=%.4f): mean %+.1f, sd %.2f (expected %.2f), kurtosis %.4f (3), chi2 = %.1f on %d bins\n",
           theta, w.k, w.J, w.base.s, mean, sqrt(var - mean * mean), sd, m4 / (var * var), chi, df - 1);
    prg_free(&g); free(h);
}
int main(void) {
    ntt_init();
    int64_t qs[] = {223665545813LL, 169929479501LL, 342255555253LL};
    for (int i = 0; i < 3; i++) test_arith(qs[i]);
    Q = qs[0]; crt_init(); test_ring();
    test_cdt(6, 20000000); test_cdt(16, 20000000); test_cdt(32, 20000000);
    double th[] = {349356, 304512, 432156};
    for (int i = 0; i < 3; i++) test_wide(th[i], 20000000);
    printf(fail ? "SOME TESTS FAILED (%d)\n" : "all exact tests passed\n", fail);
    return fail != 0;
}
