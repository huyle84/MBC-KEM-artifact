/* Prints the CDT tables of the constant-time prototype for one parameter set, for renyi_check.py.
 * usage: cdt_dump sigma r t   (one line "s n k J" per table, followed by its n entries) */
#define main mbckem_ct_main
#include "mbckem_ct.c"
#undef main
static void dump(const cdt_t *t, int k, int J) {
    printf("%.17g %d %d %d\n", t->s, t->n, k, J);
    for (int i = 0; i < t->n; i++) printf("%lld\n", (long long)t->cdt[i]);
}
int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: %s sigma r t\n", argv[0]); return 1; }
    double sg = atof(argv[1]), r = atof(argv[2]), t = atof(argv[3]);
    cdt_t a, b; wide_t w;
    cdt_init(&a, sg); cdt_init(&b, r); wide_init(&w, 2 * r * t);
    dump(&a, 0, 0); dump(&b, 0, 0); dump(&w.base, w.k, w.J);
    return 0;
}
