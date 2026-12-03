#!/usr/bin/env python3
"""Statistical distance and Renyi divergence of order 2 between the CDT tables of the
constant-time prototype and the exact discrete Gaussian D_{Z,s}, for the sets in sets.txt.
Build first: gcc -O2 -fopenmp -o cdt_dump cdt_dump.c -lcrypto -lm.  Needs mpmath."""
import subprocess, sys, os
from mpmath import mp, mpf, exp, pi, log, nsum, inf
mp.dps = 80
here = os.path.dirname(os.path.abspath(__file__))

def tables(sg, r, t):
    out = subprocess.check_output([os.path.join(here, 'cdt_dump'), sg, r, t]).decode().split()
    i, res = 0, []
    while i < len(out):
        s, n, k, J = mpf(out[i]), int(out[i+1]), int(out[i+2]), int(out[i+3]); i += 4
        res.append((s, n, k, J, [int(v) for v in out[i:i+n]])); i += n
    return res

def measure(s, n, cdt):
    T = mpf(2) ** 63
    qa = [(cdt[0] + 1) / T] + [(cdt[x] - cdt[x-1]) / T for x in range(1, n)]   # law of |X|
    Z = 1 + 2 * nsum(lambda x: exp(-pi * x * x / s**2), [1, inf])
    P = lambda x: exp(-pi * mpf(x)**2 / s**2) / Z
    sd = abs(qa[0] - P(0)) + sum(2 * abs(qa[x] / 2 - P(x)) for x in range(1, n))
    sd = (sd + 1 - P(0) - 2 * sum(P(x) for x in range(1, n))) / 2
    r2 = qa[0]**2 / P(0) + sum(2 * (qa[x] / 2)**2 / P(x) for x in range(1, n) if qa[x] > 0)
    return sd, r2

worst_sd, worst_r2 = mpf(0), mpf(0)
for line in open(os.path.join(here, sys.argv[1] if len(sys.argv) > 1 else 'sets.txt')):
    f = line.split()
    if len(f) < 9: continue
    name, sg, r, t = f[0], f[6], f[7], f[8]
    for s, n, k, J, cdt in tables(sg, r, t):
        sd, r2 = measure(s, n, cdt)
        worst_sd, worst_r2 = max(worst_sd, sd), max(worst_r2, r2 - 1)
        print('%-12s s=%9.4f entries=%3d  log2 SD=%7.2f  log2(R2-1)=%7.2f' % (name, float(s), n, float(log(sd, 2)), float(log(r2 - 1, 2))))
print('worst: log2 SD=%.2f, log2(R2-1)=%.2f' % (float(log(worst_sd, 2)), float(log(worst_r2, 2))))
