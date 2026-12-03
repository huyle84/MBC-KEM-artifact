/* CCA-secure MBC-KEM: the Fujisaki-Okamoto transform with explicit rejection applied to the
 * constant-time prototype mbckem_ct.c (which this file includes unchanged).
 *
 *   Encaps(mpk, id):  m <- {0,1}^256;  c = Enc(mpk, id, m; G(id, m));  K = H(id, m, c)
 *   Decaps(k, id, c): m' = Dec(k, c);  c' = Enc(mpk, id, m'; G(id, m'));
 *                     return H(id, m', c) if c' = c, and reject otherwise
 *
 * G(id, m) is the SHAKE256 stream PRG(m, domain 11, id), used directly as the coins of Enc, and
 * H(id, m, c) = SHAKE256("MBC-KEM-H" || id || m || c) truncated to 32 bytes.  The prototype hashes
 * the ciphertext in its in-memory form (unpacked 64-bit coefficients).  Decaps compares c' with c
 * over all coefficients without early exit and branches only on the public accept/reject bit.
 *
 * usage: mbckem_cca <name> d mp p k q sigma r t [threads] [trials]
 */
#define MBC_NO_MAIN
#include "mbckem_ct.c"

#define DOM_G 11u
static const char H_LABEL[] = "MBC-KEM-H";

/* Enc with a given message: identical to encaps() of mbckem_ct.c except that the N message
 * bits are an input instead of being drawn from the coins */
static void encrypt_msg(uint64_t id, prg_t *g, const uint8_t *Mbits, int64_t *c1, int64_t *c0) {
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
    for (int i = 0; i < NN; i++) c0[i] = modq(c0[i] + wide_sample(&WIDE, g) + (half & -(int64_t)Mbits[i]));
    free(u); free(sh);
}
static void bits_to_bytes(const uint8_t *bits, uint8_t m[32]) {
    memset(m, 0, 32);
    for (int i = 0; i < NN; i++) m[i >> 3] |= (uint8_t)(bits[i] << (i & 7));
}
static void bytes_to_bits(const uint8_t m[32], uint8_t *bits) {
    for (int i = 0; i < NN; i++) bits[i] = (m[i >> 3] >> (i & 7)) & 1;
}
static void hash_H(uint64_t id, const uint8_t m[32], const int64_t *c1, const int64_t *c0, uint8_t key[32]) {
    EVP_MD_CTX *ctx = EVP_MD_CTX_new();
    EVP_DigestInit_ex(ctx, EVP_shake256(), NULL);
    EVP_DigestUpdate(ctx, H_LABEL, sizeof H_LABEL - 1);
    EVP_DigestUpdate(ctx, &id, 8);
    EVP_DigestUpdate(ctx, m, 32);
    EVP_DigestUpdate(ctx, c1, sizeof(int64_t) * (size_t)MP * NN);
    EVP_DigestUpdate(ctx, c0, sizeof(int64_t) * NN);
    EVP_DigestFinalXOF(ctx, key, 32);
    EVP_MD_CTX_free(ctx);
}
/* coins of Enc for (id, m): the stream PRG(m, DOM_G, id), i.e. G(id, m) */
static void encrypt_det(uint64_t id, const uint8_t m[32], int64_t *c1, int64_t *c0) {
    uint8_t bits[NN]; prg_t g;
    bytes_to_bits(m, bits);
    prg_init_secret(&g, m, DOM_G, id);
    encrypt_msg(id, &g, bits, c1, c0);
    prg_free(&g);
}
static void encaps_cca(uint64_t id, prg_t *rng, uint8_t key[32], int64_t *c1, int64_t *c0) {
    uint8_t m[32];
    for (int i = 0; i < 4; i++) { uint64_t w = prg_u64(rng); memcpy(m + 8 * i, &w, 8); }
    encrypt_det(id, m, c1, c0);
    hash_H(id, m, c1, c0, key);
}
/* returns 1 and K on acceptance, 0 on rejection */
static int decaps_cca(const int64_t *k, uint64_t id, const int64_t *c1, const int64_t *c0, uint8_t key[32]) {
    uint8_t bits[NN], m[32];
    int64_t *r1 = malloc(sizeof(int64_t) * (size_t)MP * NN), r0[NN];
    decaps(k, c1, c0, bits);
    bits_to_bytes(bits, m);
    encrypt_det(id, m, r1, r0);
    uint64_t diff = 0;                                    /* constant-time comparison */
    for (size_t x = 0; x < (size_t)MP * NN; x++) diff |= (uint64_t)(r1[x] ^ c1[x]);
    for (int x = 0; x < NN; x++) diff |= (uint64_t)(r0[x] ^ c0[x]);
    int ok = (int)(1 ^ ((diff | (0 - diff)) >> 63));
    hash_H(id, m, c1, c0, key);
    free(r1);
    PUBLIC(&ok, sizeof ok);                               /* acceptance is public */
    if (!ok) memset(key, 0, 32);
    return ok;
}

#ifndef CCA_NO_MAIN
static double now_c(void) { struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts); return ts.tv_sec + ts.tv_nsec * 1e-9; }
static int cmpd_c(const void *a, const void *b) { double x = *(double *)a, y = *(double *)b; return x < y ? -1 : x > y; }

int main(int argc, char **argv) {
    if (argc < 10) { fprintf(stderr, "usage: %s name d mp p k q sigma r t [threads] [trials]\n", argv[0]); return 1; }
    const char *name = argv[1];
    D = atoi(argv[2]); MP = atoi(argv[3]); P = atoi(argv[4]); K = atoi(argv[5]); Q = atoll(argv[6]);
    SIG = atof(argv[7]); RR = atof(argv[8]); TT = atof(argv[9]); RENC = 2 * RR * TT; L = P * P;
    int threads = argc > 10 ? atoi(argv[10]) : 1, trials = argc > 11 ? atoi(argv[11]) : 20;
    ntt_init(); crt_init(); cdt_init(&CDT_SIG, SIG); cdt_init(&CDT_R, RR); wide_init(&WIDE, RENC);
    if (getrandom(SEED_A, 32, 0) != 32 || getrandom(MSK, 32, 0) != 32) return 2;
    printf("== %s (CCA, FO with explicit rejection): N=256 d=%d m'=%d (n=%d, m=%d) p=%d k=%d L=%d q=%lld (log2 %.2f) sigma=%.0f r=%.0f t=%.0f R=%.0f threads=%d\n",
           name, D, MP, D * NN, MP * NN, P, K, L, (long long)Q, log2((double)Q), SIG, RR, TT, RENC, threads);
    double t0 = now_c(); setup(threads); double t_setup = now_c() - t0;
    printf("setup: %.2f s wall (%d threads)\n", t_setup, threads);
    prg_t rng; uint8_t s0[32]; if (getrandom(s0, 32, 0) != 32) return 2; prg_init_secret(&rng, s0, 12, 0);
    prg_t gid; uint8_t s1[32]; if (getrandom(s1, 32, 0) != 32) return 2; prg_init(&gid, s1, 10, 0);
    int64_t *k = malloc(sizeof(int64_t) * MP * NN), *c1 = malloc(sizeof(int64_t) * MP * NN), c0[NN];
    uint8_t Ke[32], Kd[32];
    double *tk = malloc(sizeof(double) * trials), *te = malloc(sizeof(double) * trials), *td = malloc(sizeof(double) * trials);
    int fails = 0, rejected_valid = 0, accepted_tampered = 0;
    for (int tr = 0; tr < trials; tr++) {
        uint64_t id = prg_u64(&gid); if (K * log2(P) < 64) id %= (uint64_t)pow(P, K);
        t0 = now_c(); keygen(id, k); tk[tr] = now_c() - t0;
        t0 = now_c(); encaps_cca(id, &rng, Ke, c1, c0); te[tr] = now_c() - t0;
        PUBLIC(c1, sizeof(int64_t) * MP * NN); PUBLIC(c0, sizeof c0);
        t0 = now_c(); int ok = decaps_cca(k, id, c1, c0, Kd); td[tr] = now_c() - t0;
        PUBLIC(Ke, 32); PUBLIC(Kd, 32);
        if (!ok) rejected_valid++; else if (memcmp(Ke, Kd, 32)) fails++;
        /* a modified ciphertext must be rejected: add 1 to one coefficient of c1 (not timed) */
        size_t pos = (size_t)(prg_u64(&gid) % ((uint64_t)MP * NN));
        c1[pos] = (c1[pos] + 1) % Q;
        if (decaps_cca(k, id, c1, c0, Kd)) accepted_tampered++;
    }
    qsort(tk, trials, sizeof(double), cmpd_c); qsort(te, trials, sizeof(double), cmpd_c); qsort(td, trials, sizeof(double), cmpd_c);
    printf("keygen (median of %d): %.2f ms\nencaps: %.2f ms\ndecaps: %.2f ms\n", trials, 1e3 * tk[trials / 2], 1e3 * te[trials / 2], 1e3 * td[trials / 2]);
    printf("valid ciphertexts rejected: %d / %d; wrong keys: %d; modified ciphertexts accepted: %d / %d\n",
           rejected_valid, trials, fails, accepted_tampered, trials);
    return (rejected_valid || fails || accepted_tampered) ? 1 : 0;
}
#endif
