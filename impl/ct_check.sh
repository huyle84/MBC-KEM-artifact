#!/bin/sh
# Constant-time check of mbckem_ct.c and mbckem_cca.c with valgrind's memcheck (the ctgrind/TIMECOP method).
# The build with -DCT_CHECK marks every secret PRG output (master-seed components, encryption
# coins) as undefined; memcheck then reports any branch or memory address that depends on it.
# The public key U and the ciphertext are declassified, and the two session keys are declassified
# only for the final comparison.  Each parameter set runs with its own q, sigma, r and t (hence its
# own sampler tables and wide-noise convolution) at small module dimensions (d=2, m'=4, p=5, k=2).
# Valgrind does not execute AVX-512, so the checked builds use -march=x86-64-v3 (AVX2), the flags of
# run_bench.sh.  Two controls show that the check is sensitive: the original mbckem.c with the same
# marking, and mbckem_ct.c with one deliberate secret-dependent branch.
# Requires: gcc, OpenSSL 3, valgrind (with valgrind/memcheck.h).
set -e
cd "$(dirname "$0")"
status=0
for opt in O3 O2; do
  gcc -$opt -march=x86-64-v3 -fopenmp -DCT_CHECK -g -o mbckem_ct_check mbckem_ct.c -lcrypto -lm
  while read name d mp p k q sg r t; do
    out=$(valgrind --error-exitcode=9 ./mbckem_ct_check $name-toy 2 4 5 2 $q $sg $r $t 1 3 2>&1) || status=1
    printf '%-4s %-14s %s | %s\n' "-$opt" "$name" "$(echo "$out" | grep -o 'ERROR SUMMARY: [0-9]* errors')" "$(echo "$out" | grep 'decapsulation failures')"
  done < sets.txt
done
# control 1: the original prototype with the same secret marking (expected: many errors)
sed -e 's|#include <openssl/evp.h>|#include <openssl/evp.h>\n#include <valgrind/memcheck.h>|' \
    -e 's|    g->pos = 0; g->len = sizeof g->buf;|    g->pos = 0; g->len = sizeof g->buf; { uint32_t dom; memcpy(\&dom, g->seed + 32, 4); if (dom != 1) VALGRIND_MAKE_MEM_UNDEFINED(g->buf, sizeof g->buf); }|' \
    -e 's|uint64_t id = prg_u64(&g);|uint64_t id = (uint64_t)rand() * 2654435761u;|' \
    -e 's|double t0 = now(); setup(threads); double t_setup = now() - t0;|double t0 = now(); setup(threads); double t_setup = now() - t0; VALGRIND_MAKE_MEM_DEFINED(U, sizeof(int64_t) * (size_t)L * D * NN);|' \
    mbckem.c > control_original.c
gcc -O3 -march=x86-64-v3 -fopenmp -g -o control_original control_original.c -lcrypto -lm
set -- $(head -1 sets.txt)
echo "control, original mbckem.c: $(valgrind ./control_original $1-toy 2 4 5 2 $6 $7 $8 $9 1 3 2>&1 | grep -o 'ERROR SUMMARY: [0-9]* errors from [0-9]* contexts')"
# control 2: one secret-dependent branch planted in Decaps (expected: reported at that line)
sed 's|        Kbits\[i\] = (uint8_t)(above \& below);|        Kbits[i] = (uint8_t)(above \& below); if (Kbits[i] \&\& i == 0) __asm__ volatile("");|' mbckem_ct.c > control_canary.c
gcc -O3 -march=x86-64-v3 -fopenmp -DCT_CHECK -g -o control_canary control_canary.c -lcrypto -lm
echo "control, planted branch: $(valgrind ./control_canary $1-toy 2 4 5 2 $6 $7 $8 $9 1 3 2>&1 | grep -E -o 'ERROR SUMMARY: [0-9]* errors|at 0x[0-9A-F]*: decaps \(control_canary.c:[0-9]*\)' | tr '\n' ' ')"
# CCA variant (mbckem_cca.c): the same marking; the message recovered in decapsulation, the coins
# G(id, m) and the re-encryption are secret, and only the accept/reject bit is declassified.
for opt in O3 O2; do
  gcc -$opt -march=x86-64-v3 -fopenmp -DCT_CHECK -g -o mbckem_cca_check mbckem_cca.c -lcrypto -lm
  while read name d mp p k q sg r t; do
    out=$(valgrind --error-exitcode=9 ./mbckem_cca_check $name-toy 2 4 5 2 $q $sg $r $t 1 3 2>&1) || status=1
    printf '%-4s %-16s %s | %s\n' "-$opt" "$name" "$(echo "$out" | grep -o 'ERROR SUMMARY: [0-9]* errors')" "$(echo "$out" | grep 'rejected')"
  done < sets_cca.txt
done
# control 3: a secret-dependent branch on the comparison value in CCA decapsulation
sed 's|    int ok = (int)(1 ^ ((diff \| (0 - diff)) >> 63));|    int ok = (int)(1 ^ ((diff \| (0 - diff)) >> 63)); if (diff == 12345) __asm__ volatile("");|' mbckem_cca.c > control_cca.c
gcc -O3 -march=x86-64-v3 -fopenmp -DCT_CHECK -g -o control_cca control_cca.c -lcrypto -lm
set -- $(head -1 sets_cca.txt)
echo "control, planted branch in CCA decapsulation: $(valgrind ./control_cca $1-toy 2 4 5 2 $6 $7 $8 $9 1 3 2>&1 | grep -E -o 'ERROR SUMMARY: [0-9]* errors|at 0x[0-9A-F]*: decaps_cca \(control_cca.c:[0-9]*\)' | sort -u | tr '\n' ' ')"
rm -f mbckem_ct_check mbckem_cca_check control_original control_canary control_cca control_original.c control_canary.c control_cca.c
[ $status -eq 0 ] && echo "constant-time check: no secret-dependent branches or addresses reported" || echo "constant-time check: FAILED"
exit $status
