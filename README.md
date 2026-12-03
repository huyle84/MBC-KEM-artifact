# Artifact: parameters, sizes and comparisons of MBC-KEM

Artifact for the paper "Tightly Secure Post-Quantum Key Insulation from Bounded-Collusion
Module-Lattice IBE", including its chosen-ciphertext secure variant (section "CCA variant" below).

## Contents

| File | What it does |
|---|---|
| `params/mbc_params.py` | Recomputes, from the formulas of the paper, the three parameter sets, the sizes and statistical terms of every table, the correctness thresholds, the comparison of the two proofs at fixed moduli, the exploratory grid, the generic ML-KEM-768 baseline, the summed-key candidates, the traffic crossovers, the flooding baseline and the integer baseline. Python 3, standard library only. |
| `estimator/runs.py` | Driver for the lattice estimator on the LWE instances of the paper. It prints the estimator revision and reports a row as `ok` only if every required attack returned a finite cost. |
| `estimator_instances.json` | The 42 instances, as written by `params/mbc_params.py --emit-instances`. |
| `params/params_selected.json` | The three selected sets (`d`, `m'`, `sigma`, `r`, `q`, `p`, `k`), read by `estimator/run_mbc.py`. |
| `estimator/run_mbc.py` | The driver that produced the logs below: one set and one cost model per call. |
| `estimator/logs/` | Estimator output for the three sets and the integer baseline, with the core-SVP model (`*_adps.log`) and the default model (`*_default.log`); source of the estimator table and of the integer figures in Appendix B. |
| `estimator/sageshim/` | Compatibility layer: a minimal `sage.all` built on `mpmath` and `scipy`, so that the estimator runs under plain Python. |
| `impl/mbckem_ct.c` | Constant-time C prototype of MBC-KEM, the code of the timing table: full-scan CDT samplers, a convolution sampler for the wide noise, Barrett reduction and branch-free CRT and decoding. Same command line and output as `mbckem.c`. |
| `impl/mbckem.c` | The earlier prototype without constant-time measures, kept for the comparison in Appendix B. |
| `impl/run_bench.sh`, `impl/sets.txt` | Build command for both prototypes and the three parameter sets of the timing table. |
| `impl/bench_final.log` | Output of `run_bench.sh`: for each set, both prototypes in turn, with setup time, upper medians of 50 runs of KeyGen, Encaps and Decaps, decapsulation failures, largest noise and largest key norm. Source of the timing table and of the comparison in Appendix B. |
| `impl/bench_repeat.log` | A second run of `run_bench.sh`, to show the variation between runs. |
| `impl/ct_check.sh`, `impl/ct_check.log` | Constant-time check with valgrind's memcheck, its two controls, and its output. |
| `impl/mbckem_cca.c` | CCA variant: the Fujisaki-Okamoto transform with explicit rejection on top of `mbckem_ct.c` (included unchanged). The coins are `G(id, m)`, the key is `H(id, m, c)`, and decapsulation re-encrypts and compares in constant time. |
| `impl/sets_cca.txt`, `impl/run_bench_cca.sh`, `impl/bench_cca.log` | The CCA parameter sets (decapsulation failure bound 2^-192), and the benchmark of the CPA and CCA prototypes on them. |
| `params/params_cca.json` | The CCA sets, written by `python3 params/mbc_params.py --kappa 192 --sets-only --json params/params_cca.json`. |
| `estimator/logs/*-CCA_*.log` | Lattice-estimator output for the CCA sets (core-SVP and default cost models). |
| `impl/test_ct.c` | Unit tests: the constant-time arithmetic against the `%`-based code, ring products against schoolbook multiplication, and both samplers against `D_{Z,s}`. |

## Commands

Run from this directory.

```
python3 params/mbc_params.py                      # all figures, about 20 seconds
python3 params/mbc_params.py --emit-instances     # the same, and rewrites estimator_instances.json
python3 estimator/runs.py --selftest              # checks the reporting logic of the driver; no SageMath needed
```

With SageMath and a checkout of https://github.com/malb/lattice-estimator on the module path:

```
sage -python estimator/runs.py                    # groups main and below
sage -python estimator/runs.py fixed summed       # the fixed-modulus instances and the summed-key candidates
sage -python estimator/runs.py grid flooding integer
```

Reproducing the logs of `estimator/logs/` with the compatibility layer instead of SageMath
(needs `mpmath` and `scipy`; one call takes about ten minutes on one core):

```
PYTHONPATH=estimator/sageshim:/path/to/lattice-estimator python3 estimator/run_mbc.py KI-20-Q16 adps
PYTHONPATH=estimator/sageshim:/path/to/lattice-estimator python3 estimator/run_mbc.py KI-20-Q16 default
```

The set names are `KI-20-Q16`, `KI-20-Q64`, `IBE-128-Q16` and `INT-v2` (integer baseline).
The compatibility layer has been used only with `estimator/run_mbc.py`; `estimator/runs.py`
needs native SageMath.

C prototypes (Linux, GCC with OpenMP, OpenSSL 3 for SHAKE256; valgrind for the check):

```
sh impl/run_bench.sh                              # builds both prototypes, rewrites impl/bench_final.log (about 7 minutes)
sh impl/ct_check.sh                               # constant-time check of both prototypes, about 20 seconds
sh impl/run_bench_cca.sh                          # CPA and CCA prototypes on the CCA sets, rewrites impl/bench_cca.log
gcc -O3 -march=x86-64-v3 -o impl/test_ct impl/test_ct.c -lcrypto -lm && impl/test_ct   # unit tests, about 20 seconds
```

The timings in the paper were measured on one Intel Xeon core at 2.1 GHz (cloud virtual machine
with 2 cores and 8 GB of memory), GCC 13.3 with `-O3 -march=x86-64-v3`, OpenSSL 3.0.13; Setup uses
2 threads. Each reported figure is the upper median (the 26th of 50 sorted runs); individual runs are
not saved. Encapsulation is timed with the public matrix in memory and recomputes the period sum
`u_id` on every call. Decapsulation is timed without the noise diagnostic, which the harness computes
afterwards. Identities are 64-bit integers; for the two KI sets they are drawn from the code space
of `p^k` messages.

Constant-time check. `ct_check.sh` builds `mbckem_ct.c` with `-DCT_CHECK`, which marks every output
of the secret PRG instances (component keys, encryption coins) as undefined for memcheck and
declassifies only `U` and the ciphertext. It runs each parameter set at small dimensions
(`d=2`, `m'=4`, `p=5`, `k=2`) with that set's `q`, `sigma`, `r` and `t`, at `-O3` and `-O2`.
Memcheck then reports every branch or memory address that depends on secret data. Valgrind does
not execute AVX-512, so the checked builds and the benchmarks use `-march=x86-64-v3` (AVX2).
Two controls show that the check is sensitive: the earlier `mbckem.c` with the same marking
(more than 240 error contexts; 241 in the run of `ct_check.log`, the exact count depends on the toolchain) and `mbckem_ct.c` with one planted secret-dependent branch (reported at that
line). Memcheck does not flag division; in the binary, `div` instructions act only on public data
(initialisation, expansion of `A`, the Reed-Solomon encoding, constants derived from `q`, the
harness).

## What the checker prints

| Part | Content | In the paper |
|---|---|---|
| 1 | the three MBC-KEM sets: `m'`, `beta`, `t`, noise width, modulus, statistical terms, sizes | parameter table |
| 2 | Proposition C.1 at the moduli of Part 1: `m'` = 54 and 66, thresholds 210441336586 and 159407981314, ciphertexts 66880 and 81472 bytes | table of the two proofs at fixed moduli |
| 3 | least rank and `m'` for each `sigma` under both proofs, in the range 4 to 11 | exploratory grid |
| 4 | generic cover-free construction from ML-KEM-768 | comparison table, Appendix C |
| 5 | summed-key candidates: moduli, sizes, targets | table of candidate sets |
| 6 | traffic: public key plus `M` ciphertexts, crossovers 2523 and 2741 | Section 7.4 |
| 7 | side calculations: sampler gap, sufficient widths of Boudgoust and Lapiha, the constant of Lemma 4.2 | Sections 4 and 7.3 |
| 8, 12 | primal core-SVP counts, the rank below the selected one, the fixed-modulus instances | Sections 7.1, 7.2 and 7.4 |
| 9 | operation counts, unit conversions, margins of the summed-key candidates | Sections 1, 6 and 7.3 |
| 10 | flooding baseline, searched from its stated rules, and the cutoff probability | flooding table, Appendix B |
| 11 | integer one-bit baseline | comparison table, Appendix B |

## Scope of the security figures

Every core-SVP figure printed by the checker is a classical count for the primal attack
(least block size `b` satisfying the uSVP condition, cost `2^(0.292 b)`). It ignores dual and
hybrid attacks and it is not the lattice estimator. It returns 118.6, 182.2 and 255.2 for
ML-KEM-512, ML-KEM-768 and ML-KEM-1024. The constant `EST_REF` holds the three estimator
figures reported in the paper; the checker reads them and does not recompute them.

The driver `estimator/runs.py` has been tested with simulated results (`--selftest`). The logs in
`estimator/logs/` were produced with `estimator/run_mbc.py` and the main branch of the lattice
estimator in November 2026; the estimator commit is not recorded in these logs. In all eight logs
`bdd_mitm_hybrid` returned no finite cost (`NaN`); the minima in the paper are taken over usvp, bdd,
dual and dual-hybrid. The summed-key construction is not implemented.

The flooding moduli (Part 10) are computed with exact integer arithmetic: the least prime
`q = 5 mod 8` with `q > 4 (B0 + B sqrt(m) beta)`, `B0` rounded up to an integer.

## CCA variant

The paper proves the Fujisaki-Okamoto variant `MBC-KEM-CCA` chosen-ciphertext secure in the
random-oracle model. The proof needs a decapsulation failure bound of 2^-192, enough for 2^64
random-oracle queries, instead of 2^-128. The parameter script selects these sets with
`--kappa 192`:

```
python3 params/mbc_params.py --kappa 192 --sets-only --json params/params_cca.json
MBC_PARAMS=params/params_cca.json PYTHONPATH=estimator/sageshim:/path/to/lattice-estimator python3 estimator/run_mbc.py KI-20-Q16-CCA adps
```

`estimator/run_mbc.py` reads the file named by `MBC_PARAMS` (default `params/params_selected.json`).
Without options, `params/mbc_params.py` prints the same output as before. `impl/ct_check.sh` also
checks `mbckem_cca.c`, with a third control: a branch planted on the comparison value, which
memcheck reports.
