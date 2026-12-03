# Files still to be added before publishing

This folder was assembled from the copies of the artifact that exist in the
`DUAL SYSTEM ENCRYPTION` folder. The v14 state of the following files lives only
in the GitHub clone of the artifact repository (the `artifact_v14_updates/` folder
in `MBC_KEM_asiaCCS/` is empty on Google Drive). Copy them from the clone, keeping
the paths, then delete this file:

| Path | Why it is needed |
|---|---|
| `impl/mbckem_ct.c` | constant-time prototype; source of the timing table; `impl/mbckem_cca.c` includes it, so the CCA build fails without it |
| `impl/test_ct.c` | unit tests of the constant-time arithmetic and samplers |
| `impl/run_bench.sh` | v14 version, builds both prototypes (the older one built only `mbckem.c`) |
| `impl/bench_final.log` | v14 timings (Table 5 of the papers) |
| `impl/bench_repeat.log` | second benchmark run |
| `estimator/runs.py` | estimator driver for the 42 instances |

`impl/mbckem.c` is the earlier prototype from the 27-11-2026 artifact; check that it is
identical to the copy in the clone.
