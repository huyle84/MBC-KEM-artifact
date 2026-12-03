#!/usr/bin/env python3
"""Figures of the paper (MBC-KEM and the summed-key construction).

Standard library only.  Run:  python3 params/mbc_params.py   (about two minutes)

Part 1  The three parameter sets of MBC-KEM, recomputed from the formulas of the paper.
Part 2  Proposition C.1 (guessing with re-randomisation): targets, and the least m' at the
        moduli of Part 1, with d, q, sigma, r, t and the noise width 2rt of Part 1 all kept (the paper calls
        this width theta from v8 on; the code keeps the name R).  Proposition C.1 applies Lemma 4.3 to A alone (ell = d rows);
        Theorem 4.1 applies it to the augmented matrix (ell = d + 1 rows).
Part 3  Matched search: least rank d for each sigma under Theorem 4.1 and under Proposition C.1,
        on a common statistical budget, with the user-key encoding width of each candidate.
Part 4  The generic cover-free construction with ML-KEM-768 (FIPS 203 sizes).
Part 5  The summed-key construction: correctness bound, moduli, sizes, targets.
Part 6  Traffic: public key plus M ciphertexts.
Part 7  Side calculations quoted in the text (sampler gap, smoothing comparison, scalar case).
Part 8  ROUGH core-SVP counts for the candidate sets.
Part 9  Operation counts, unit conversions and the margins of the summed-key candidates.
Part 10 The flooding baseline (its table in Appendix B and the flooding rows of Table 1), searched from its stated rules.
Part 11 The integer one-bit baseline of Table 1.
Part 12 The rank below the selected one, and the fixed-modulus instances under the primal count.

With --kappa K the correctness target of Lemma 3.1 becomes 2^-K (default 128); K = 192 gives the CCA
sets of the journal version.  With --sets-only the script prints the three selected sets and stops; adding
--json FILE writes them in the format of params_selected.json for estimator/run_mbc.py, e.g.
    python3 params/mbc_params.py --kappa 192 --sets-only --json params/params_cca.json
With the option --emit-instances the script also writes estimator_instances.json, the list of
LWE instances behind the tables, for estimator/runs.py.

Parts 1, 2, 4, 5, 6 and 7 are exact arithmetic on the stated formulas.  Every choice of a
rank (d in Part 3, h in Part 5) and every core-SVP figure rests on primal_usvp() below, a
primal-uSVP count written for this check.  Its figures are CLASSICAL core-SVP estimates
(0.292 b).  A quantum work factor needs a separate cost model.  It is NOT the lattice estimator and it ignores
dual and hybrid attacks.  It returns 118.6 / 182.2 / 255.2 for ML-KEM-512/768/1024.  The
paper marks every figure that depends on it as preliminary.  A lattice-estimator run supersedes it.
EST_REF below holds the three estimator figures that the authors report in their Table 4.  This
script only reads them; printing them here does not validate them.
"""
from math import sqrt, log, log2, pi, e, exp, expm1, floor, ceil, isqrt
import sys, json

N = 256
MiB = 2 ** 20
KiB = 1024


def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def delta_bkz(b):
    return ((pi * b) ** (1.0 / b) * b / (2 * pi * e)) ** (1.0 / (2 * (b - 1)))


def primal_usvp(n, q, m_max, s_err, s_sec):
    lq = log(q)
    for b in range(60, 1500):
        ld = log(delta_bkz(b))
        for m in range(max(n // 4, 50), m_max + 1, 16):
            d = n + m + 1
            lvol = m * lq + n * log(s_err / s_sec)
            if log(s_err) + 0.5 * log(b) <= (2 * b - d - 1) * ld + lvol / d:
                return b
    return None


def eta_Z(n, log2eps):
    """Upper bound on the smoothing parameter of Z^n: sqrt(ln(2n(1+1/eps))/pi)."""
    return sqrt((log(2 * n) + (-log2eps) * log(2)) / pi)


SETS = {
    'KI-20/16':   dict(T=20,  Q=16, p=53,  k=4,  d=7, sigma=32),
    'KI-20/64':   dict(T=20,  Q=64, p=131, k=3,  d=7, sigma=16),
    'IBE-128/16': dict(T=128, Q=16, p=257, k=16, d=7, sigma=16),
}
for S in SETS.values():
    S['L'] = S['p'] ** 2
    S['w'] = S['p'] - S['Q'] * (S['k'] - 1)      # components of a target that stay uncovered
r = 6
kappa = int(sys.argv[sys.argv.index('--kappa') + 1]) if '--kappa' in sys.argv else 128
SIGMAS = (8, 16, 32, 64)
LOG_EPS = -135            # eps = eps_r for Theorem 4.1; Proposition C.1 uses eps = eps_r = 2^-135 / (L/w)
KEY_EXP = 4.97            # Lemma 4.2: the key bound fails with probability <= (N/2) 2^(-KEY_EXP m') per key.
                          # The optimal Chernoff parameter gives (2 pi - 1 - ln(2 pi)) / ln 2 = 4.9705...
EST_REF = {'KI-20/16': 140.8, 'KI-20/64': 142.9, 'IBE-128/16': 137.8}   # least classical core-SVP in the paper's estimator table
STAT_BUDGET = -128        # log2 of the bound required of the SUM of the statistical terms


def key_bits(S, sg, m):
    """Least signed width b such that some coefficient of a user key leaves [-2^(b-1), 2^(b-1)-1]
    with probability at most 2^-128, by the subgaussian tail and a union bound over m coefficients.
    The bound is for independently sampled components."""
    s = sqrt(S['p']) * sg
    b = 2
    while True:
        lim = 2 ** (b - 1) - 1
        lo = log2(m) + 1 - pi * (lim / s) ** 2 / log(2)
        if lo <= -128:
            return b, lo
        b += 1


def log2sum(xs):
    hi = max(xs)
    return hi + log2(sum(2 ** (x - hi) for x in xs if x - hi > -1000))


def stat_tight(D, log_eps):
    """log2 of 2 eps_RR + 2 delta_beta + delta_aug + eps/(1-eps), with eps_RR <= 8 eps_r = 8 eps."""
    return log2sum([4 + log_eps, log_eps + log2(1 / (1 - 2 ** log_eps)), 1 + D['dbeta'], D['daug']])


def stat_guess(D, log_eps, lw):
    """log2 of (L/w)(2 eps_RR + delta_beta + delta_aug + eps/(1-eps))."""
    return lw + log2sum([4 + log_eps, log_eps + log2(1 / (1 - 2 ** log_eps)), D['dbeta'], D['daug']])


def log2_delta_aug(q, sg, ell, mp, log_eps):
    """log2 of the bound of Lemma 4.3 for a uniform matrix with ell rows, with both terms,
    gamma and eps - u_sigma.  ell = d + 1 in Theorem 4.1 and ell = d in Proposition C.1."""
    m = mp * N
    tau = sqrt(q - 1) / (sg * sqrt(N))
    assert tau > 1 / sqrt(2 * pi)
    log2C = log2(tau * sqrt(2 * pi * e)) - pi * tau * tau / log(2)
    gamma = 0.0 if N * log2C < -1000 else 2 ** (N * log2C) / (1 - 2 ** (N * log2C))
    a = ell * N * log2(q) + m * log2(1 / q + 1 / sg)
    b = 1 + mp * gamma / log(2) + ell * N / 2 * log2(q) - m * log2(sg)
    hi, lo = max(a, b), min(a, b)
    num = hi + log2(1 + 2 ** (lo - hi)) if hi - lo < 1000 else hi
    s = 2 * exp(-pi * sg * sg) / (1 - exp(-pi * sg * sg))
    log2u = log2(expm1(m * s)) if m * s > 0 else -1e9      # u_sigma <= exp(m s) - 1
    assert log2u < log_eps - 1, 'u_sigma is not below eps'
    den = log_eps + log2(1 - 2 ** (log2u - log_eps))
    return num - den


def derive(S, d, mp, log_eps=LOG_EPS, sigma=None, ell=None, q_fixed=None):
    p = S['p']
    sg = S['sigma'] if sigma is None else sigma
    m = mp * N
    beta = sqrt(p) * sg * sqrt(m)
    t = floor(sqrt(1 + beta * beta)) + 1
    R = 2 * r * t
    bound = 1 + 4 * R * sqrt(1 + beta * beta) * sqrt((kappa + log2(2 * N)) * log(2) / pi)
    if q_fixed is None:
        q = int(ceil(bound))
        while not (is_prime(q) and q % 8 == 5):
            q += 1
    else:
        q = q_fixed
    daug = log2_delta_aug(q, sg, d + 1 if ell is None else ell, mp, log_eps)
    dbeta = S['T'] + log2(N / 2) - KEY_EXP * mp
    return dict(m=m, mp=mp, d=d, sigma=sg, beta=beta, t=t, R=R, bound=bound, q=q, daug=daug, dbeta=dbeta,
                correct=q >= bound)


def least_mp(S, d, log_eps=LOG_EPS, sigma=None, lossbits=0.0, ell=None, q_fixed=None):
    """Least m' with lossbits + log2(delta_ell) <= -128 and lossbits + log2(delta_beta) <= -128,
    and with the sum of all statistical terms at most 2^STAT_BUDGET."""
    mp = d + 2
    while True:
        D = derive(S, d, mp, log_eps, sigma, ell, q_fixed)
        if D['daug'] + lossbits <= -128 and D['dbeta'] + lossbits <= -128:
            total = stat_guess(D, log_eps, lossbits) if lossbits else stat_tight(D, log_eps)
            if total <= STAT_BUDGET:
                D['stat'] = total
                return D
        mp += 1


def sizes(S, D):
    bits = D['q'].bit_length()
    U = S['L'] * D['d'] * N * bits // 8
    A = D['d'] * D['mp'] * N * bits // 8
    ct = (D['mp'] + 1) * N * bits // 8
    kb, _ = key_bits(S, D['sigma'], D['m'])
    uk = D['mp'] * N * kb // 8
    return U, A, ct, uk


SD = r / sqrt(2 * pi)


def rough(D, extra_columns=0):
    b = primal_usvp(D['d'] * N, D['q'], D['m'] + extra_columns * N, SD, SD)
    return 0.292 * b


if '--sets-only' in sys.argv:
    out = []
    print('kappa = %d' % kappa)
    for name, S in SETS.items():
        Dsel = least_mp(S, S['d'])
        U_, A_, ct_, uk_ = sizes(S, Dsel)
        beta_ = sqrt(S['p']) * Dsel['sigma'] * sqrt(Dsel['m'])
        t_ = floor(sqrt(1 + beta_ * beta_)) + 1
        # statistical terms: those of Theorem 4.1, and eps_stat = 4 eps_RR + 5 delta_beta + 2 delta_aug + 2 eps/(1-eps)
        # of the CCA theorem (eps_RR <= 8 eps)
        st_ = stat_tight(Dsel, LOG_EPS)
        cca_ = log2sum([5 + LOG_EPS, LOG_EPS + 1 + log2(1 / (1 - 2 ** LOG_EPS)), log2(5) + Dsel['dbeta'], 1 + Dsel['daug']])
        print('%-11s m\'=%d q=%d log2q=%.2f theta=%d ct=%.1f KiB mpk=%.1f MiB primal=%.1f stat(Thm 4.1)=2^%.1f eps_stat(CCA)=2^%.1f'
              % (name, Dsel['mp'], Dsel['q'], log2(Dsel['q']), 2 * r * t_, ct_ / KiB, (U_ + A_) / MiB, rough(Dsel), st_, cca_))
        out.append(dict(name=name.replace('/', '-Q') + ('-CCA' if kappa == 192 else ''), d=S['d'], n=S['d'] * N, mp=Dsel['mp'],
                        m=Dsel['m'], sigma=Dsel['sigma'], r=r, beta=beta_, t=t_, R=2 * r * t_, q=Dsel['q'],
                        p=S['p'], k=S['k'], L=S['L'], kappa=kappa))
    if '--json' in sys.argv:
        with open(sys.argv[sys.argv.index('--json') + 1], 'w') as f:
            json.dump(out, f, indent=1)
    sys.exit(0)

print('=' * 78)
print('PART 1.  MBC-KEM parameter sets')
print('=' * 78)
PAPER = {}
for name, S in SETS.items():
    D = least_mp(S, S['d'])
    PAPER[name] = D
    U, A, ct, uk = sizes(S, D)
    print('\n%s  (p,k)=(%d,%d)  L=%d  w=%d  d=%d  m\'=%d  m=%d' % (name, S['p'], S['k'], S['L'], S['w'], D['d'], D['mp'], D['m']))
    print('  beta=%.0f  t=%d  R=%d  log2 q >= %.2f  q=%d' % (D['beta'], D['t'], D['R'], log2(D['bound']), D['q']))
    print('  delta_aug <= 2^%.0f (2^%.0f at m\'-1)  delta_beta <= 2^%.1f  tau=%.0f' % (
        D['daug'], derive(S, S['d'], D['mp'] - 1)['daug'], D['dbeta'], sqrt(D['q'] - 1) / (S['sigma'] * sqrt(N))))
    print('  |mpk| = U + A = %d + %d B = %.2f MiB;  seeded A: %.2f MiB' % (U, A, (U + A) / MiB, U / MiB))
    kb, lo = key_bits(S, S['sigma'], D['m'])
    print('  ciphertext %d B = %.2f KiB;  user key (%d-bit coefficients) %d B = %.2f KiB' % (ct, ct / KiB, kb, uk, uk / KiB))
    print('  some key coefficient leaves the %d-bit range with probability <= 2^%.0f (independent components)' % (kb, lo))
    print('  sum of the statistical terms of Theorem 4.1 at eps = eps_r = 2^%d: 2^%.2f;  eta(Z^(m+N)) <= %.3f < r = 6' % (
        LOG_EPS, D['stat'], eta_Z(D['m'] + N, LOG_EPS)))

print()
print('=' * 78)
print('PART 2.  Proposition C.1 at the moduli of Part 1 (eps = eps_r = 2^-135 / (L/w), Lemma 4.3 with ell = d)')
FIXED = {}
print('=' * 78)
for name, S in SETS.items():
    D = PAPER[name]
    lw = log2(S['L'] / S['w'])
    print('\n%s  loss L/w = %d/%d = 2^%.2f;  target 128 + log2(L/w) = %.2f  (with L: %.2f)' % (name, S['L'], S['w'], lw, 128 + lw, 128 + log2(S['L'])))
    print('  t = %d > sqrt(2+beta^2) = %.4f: %s' % (D['t'], sqrt(2 + D['beta'] ** 2), D['t'] > sqrt(2 + D['beta'] ** 2)))
    eg = LOG_EPS - lw
    Dg = least_mp(S, D['d'], eg, None, lw, D['d'], D['q'])
    meets = EST_REF[name] >= 128 + lw
    usable = False   # set below
    bits = D['q'].bit_length()
    ctg = (Dg['mp'] + 1) * N * bits // 8
    ctt = (D['mp'] + 1) * N * bits // 8
    Ag = D['d'] * Dg['mp'] * N * bits // 8
    Ug = S['L'] * D['d'] * N * bits // 8
    kb, lo = key_bits(S, S['sigma'], Dg['m'])
    ukg = Dg['m'] * kb // 8
    # keep t and R of Part 1: only m' changes
    bound_keep = 1 + 4 * D['R'] * sqrt(1 + Dg['beta'] ** 2) * sqrt((kappa + log2(2 * N)) * log(2) / pi)
    keep_ok = D['q'] >= bound_keep and D['t'] > sqrt(2 + Dg['beta'] ** 2)
    print('  at the modulus of Part 1 (q = %d, sigma = %d): least m\' = %d, MLWE sample columns %d (tight instance: %d)' % (D['q'], S['sigma'], Dg['mp'], Dg['mp'] + 1, D['mp']))
    print('    with t = %d and R = %d of Part 1 kept: correctness needs q >= %d: %s;  t > sqrt(2+beta_guess^2) = %.2f: %s' % (
        D['t'], D['R'], ceil(bound_keep), D['q'] >= bound_keep, sqrt(2 + Dg['beta'] ** 2), D['t'] > sqrt(2 + Dg['beta'] ** 2)))
    print('    (with t recomputed for the smaller m\': t = %d, R = %d, correctness needs q >= %.0f)' % (Dg['t'], Dg['R'], Dg['bound']))
    print('    eta(Z^(m+N)) <= %.5f < 6;  sum of the statistical terms 2^%.2f' % (eta_Z(Dg['m'] + N, eg), Dg['stat']))
    print('    reference from the estimator table for the larger instance: %.1f; target %.2f: %s' % (EST_REF[name], 128 + lw, 'met' if meets else 'NOT met'))
    usable = keep_ok and Dg['mp'] + 1 <= D['mp'] and meets
    if usable:
        FIXED[name] = (Dg['mp'], Ug + Ag, ctg, ukg)
        print('    |mpk| %d B = %.2f MiB;  ciphertext %d B = %.4f KiB (tight: %.4f KiB, %.2f%% shorter);  user key (%d bits) %d B = %.2f KiB' % (
            Ug + Ag, (Ug + Ag) / MiB, ctg, ctg / KiB, ctt / KiB, 100 * (1 - ctg / ctt), kb, ukg, ukg / KiB))
    else:
        FIXED[name] = None
        print('    no comparison at this modulus')

print()
print('=' * 78)
print('PART 3.  Matched search (ranks rest on the ROUGH classical core-SVP count)')
print('=' * 78)
print('Theorem 4.1: target 128, eps = eps_r = 2^-135, m\' columns.')
print('Proposition C.1: target 128 + log2(L/w), eps = eps_r = 2^-135/(L/w), m\'+1 columns, Lemma 4.3 with ell = d.')
print('Both: each of the (scaled) terms delta_aug, delta_beta at most 2^-128, and the SUM of all statistical terms at most 2^-128.')
MATCH = {}
for name, S in SETS.items():
    lw = log2(S['L'] / S['w'])
    print('\n%s' % name)
    for sg in SIGMAS:
        row = []
        for label, eps, target, extra, lb in (('tight', LOG_EPS, 128.0, 0, 0.0), ('guess', LOG_EPS - lw, 128 + lw, 1, lw)):
            for d in range(4, 12):
                D = least_mp(S, d, eps, sg, lb, d if extra else None)
                c = rough(D, extra)
                if c >= target:
                    U, A, ct, uk = sizes(S, D)
                    assert D['t'] > sqrt(2 + D['beta'] ** 2) and eta_Z(D['m'] + N, eps) < r
                    row.append((d, D['mp'], (U + A) / MiB, ct / KiB, c, uk / KiB, key_bits(S, sg, D['m'])[0], D['stat'], eta_Z(D['m'] + N, eps), D['q']))
                    break
        MATCH[(name, sg)] = row
        (d1, m1, p1, c1, s1, k1, b1, st1, e1, q1), (d2, m2, p2, c2, s2, k2, b2, st2, e2, q2) = row
        print('  sigma=%2d  tight d=%d m\'=%3d %7.2f MiB %7.2f KiB (%.1f) key %d bits %.1f KiB   guess d=%d m\'=%3d %7.2f MiB %7.2f KiB (%.1f) key %d bits %.1f KiB' % (
            sg, d1, m1, p1, c1, s1, b1, k1, d2, m2, p2, c2, s2, b2, k2))
print('\nlargest sum of statistical terms over the 24 configurations: 2^%.2f;  largest smoothing bound: %.4f;  key widths: %d to %d bits' % (
    max(x[7] for v in MATCH.values() for x in v), max(x[8] for v in MATCH.values() for x in v),
    min(x[6] for v in MATCH.values() for x in v), max(x[6] for v in MATCH.values() for x in v)))
same = sum(1 for v in MATCH.values() if v[0][:2] == v[1][:2])
samerank = sum(1 for v in MATCH.values() if v[0][0] == v[1][0])
fewer = sum(1 for v in MATCH.values() if v[0][0] == v[1][0] and v[1][1] < v[0][1])
print('\nsame rank in %d of %d cases (fewer columns under guessing in %d of them); one more rank under guessing in %d' % (
    samerank, len(MATCH), fewer, len(MATCH) - samerank))
for name in SETS:
    rows = [MATCH[(name, sg)] for sg in SIGMAS]
    tp = min(x[0][2] for x in rows); gp = min(x[1][2] for x in rows)
    tc = min(x[0][3] for x in rows); gc = min(x[1][3] for x in rows)
    print('  %-11s least |mpk|: tight %.2f, guess %.2f MiB (guess/tight %.3f);  least ct: tight %.2f, guess %.2f KiB (guess/tight %.3f)' % (
        name, tp, gp, gp / tp, tc, gc, gc / tc))

print()
print('=' * 78)
print('PART 4.  Generic cover-free construction, ML-KEM-768 (ek 1184 B, ct 1088 B, seed 64 B, dk 2400 B)')
print('=' * 78)
GEN = {}
for name, S in SETS.items():
    GEN[name] = (S['L'] * 1184, S['p'] * 1088)
    print('  %-11s |mpk| %d B = %.2f MiB;  ciphertext %d B = %.1f KiB;  user key %.1f KiB as seeds, %.0f KiB expanded;  loss L/w = 2^%.1f' % (
        name, GEN[name][0], GEN[name][0] / MiB, GEN[name][1], GEN[name][1] / KiB, S['p'] * 64 / KiB, S['p'] * 2400 / KiB, log2(S['L'] / S['w'])))

print()
print('=' * 78)
print('PART 5.  Summed keys: centred binomial eta = 2; rank h is a candidate (ROUGH)')
print('=' * 78)
eta = 2
SUM = {}
for name, h in (('KI-20/16', 4), ('KI-20/64', 4), ('IBE-128/16', 6)):
    S = SETS[name]
    p, L, w, T = S['p'], S['L'], S['w'], S['T']
    B2 = 2 * h * N * p * eta
    keytail = h * N * log2(2 / e)
    thr = 1 + 4 * sqrt((B2 + 1) * eta * (kappa + log2(2 * N)) * log(2))
    q = int(ceil(thr))
    while not is_prime(q):
        q += 1
    bits = q.bit_length()
    pk = L * h * N * bits // 8 + h * h * N * bits // 8
    ct = (h + 1) * N * bits // 8
    kb = ceil(log2(p * eta + 1)) + 1
    uk = h * N * kb // 8
    loss = T + log2(p / w)
    c1 = 0.292 * primal_usvp(h * N, q, h * N, 1.0, 1.0)
    c2 = 0.292 * primal_usvp(h * N, q, (h + 1) * N, 1.0, 1.0)
    SUM[name] = (pk, ct)
    print('\n%s  h=%d  p=%d  w=%d' % (name, h, p, w))
    print('  B^2 = 2hNp*eta = %d;  key bound fails with probability <= (2/e)^(hN) = 2^%.0f per key, 2^%.0f over all identities' % (B2, keytail, keytail + T))
    print('  q >= %.1f;  least prime q = %d (%d bits)' % (thr, q, bits))
    print('  |mpk| = %d B = %.2f MiB;  ciphertext %d B = %.2f KiB;  user key (%d-bit coefficients, |coeff| <= %d) %d B = %.2f KiB' % (
        pk, pk / MiB, ct, ct / KiB, kb, p * eta, uk, uk / KiB))
    print('  loss pT/w = 2^%.2f;  per-instance target 129 + log2(pT/w) = %.1f  (with pT: %.1f)' % (loss, 129 + loss, 129 + T + log2(p)))
    print('  ROUGH core-SVP: %.1f with h columns, %.1f with h+1 columns' % (c1, c2))

print()
print('=' * 78)
print('PART 6.  Traffic: |mpk| + M |ct| bytes')
print('=' * 78)
for name, S in SETS.items():
    U, A, ct, uk = sizes(S, PAPER[name])
    mbc = (U + A, ct)
    gen = GEN[name]
    sm = SUM[name]
    def cross(x, y):          # least M from which x uses fewer bytes than y; x has the larger public key
        if x[1] >= y[1]:
            return None
        return floor((x[0] - y[0]) / (y[1] - x[1])) + 1
    print('  %-11s MBC vs generic: extra |mpk| %d B = %.1f MiB, saving %d B per ct, fewer bytes from M = %s' % (
        name, mbc[0] - gen[0], (mbc[0] - gen[0]) / MiB, gen[1] - mbc[1], cross(mbc, gen)))
    print('  %-11s summed vs generic: fewer bytes from M = %s;  summed vs MBC: smaller |mpk| %s, smaller ct %s' % (
        '', cross(sm, gen), sm[0] < mbc[0], sm[1] < mbc[1]))
print('  KI-20/16 ciphertext ratio MBC / summed = %.1f' % (sizes(SETS['KI-20/16'], PAPER['KI-20/16'])[2] / SUM['KI-20/16'][1]))

print()
print('=' * 78)
print('PART 7.  Side calculations')
print('=' * 78)
R1 = PAPER['KI-20/16']['R']
print('  P[0] under a rounded continuous Gaussian and under D_{Z,R} differ by about pi/(12 R^3) = 2^%.1f at R = %d' % (log2(pi / (12 * R1 ** 3)), R1))
for name, S in SETS.items():
    D = PAPER[name]
    epsp = 3 + 128.0 / (N * D['mp'])
    rBL = sqrt((log(2 * N * D['mp']) + 130 * log(2)) / pi) * sqrt(N) * D['q'] ** ((S['d'] + 1) / D['mp']) * exp(epsp)
    r27 = 2 * exp(1 / (N * D['mp'])) * sqrt(N) * D['q'] ** ((S['d'] + 1) / D['mp'])
    print('  %-11s sufficient width from [BL26]: Lemma 27 in coefficient coordinates %.2f, Lemma 28 about %.0f;  sigma here: %d' % (name, r27, rBL, S['sigma']))
print('  Lemma 4.2: log2(sqrt(2 pi) e^(1/2 - pi)) = %.5f per unit of rank, %.5f per module column' % (
    log2(sqrt(2 * pi) * exp(0.5 - pi)), 2 * log2(sqrt(2 * pi) * exp(0.5 - pi))))
print('  scalar case N = 1: the projection has rank m, so the key bound fails with probability <= 2^(-2.485 m) per identity')

print()
print('=' * 78)
print('PART 8.  ROUGH classical core-SVP counts (to be replaced, see the header)')
print('=' * 78)
for name, S in SETS.items():
    D = PAPER[name]
    print('  MBC-KEM %-11s d=7: %.1f with m\' columns, %.1f with m\'+1 columns' % (name, rough(D), rough(D, 1)))
print('  sanity, ML-KEM-512/768/1024: %.1f / %.1f / %.1f' % (
    0.292 * primal_usvp(2 * N, 3329, 2 * N, sqrt(1.5), sqrt(1.5)),
    0.292 * primal_usvp(3 * N, 3329, 3 * N, 1.0, 1.0),
    0.292 * primal_usvp(4 * N, 3329, 4 * N, 1.0, 1.0)))

print()
print('=' * 78)
print('PART 9.  Operation counts, unit conversions, margins')
print('=' * 78)
for name, S in SETS.items():
    print('  %-11s forming u_id from p public columns: p*d*N = %d additions modulo q' % (name, S['p'] * S['d'] * N))
print('  2^20 ML-KEM-512 keys of 800 B: %.2f GiB;  2^20 ML-KEM-768 keys of 1184 B: %.2f GiB' % (
    2 ** 20 * 800 / 2 ** 30, 2 ** 20 * 1184 / 2 ** 30))
ENC = {'KI-20/16': 6.5, 'KI-20/64': 7.7, 'IBE-128/16': 8.7}     # Table 5 (constant-time prototype, impl/bench_final.log)
DEC = {'KI-20/16': 1.1, 'KI-20/64': 1.4, 'IBE-128/16': 1.5}
print('  Table 5: Encaps max/min = %.2f, Decaps max/min = %.2f; order of m\' is %s, order of Encaps is %s' % (
    max(ENC.values()) / min(ENC.values()), max(DEC.values()) / min(DEC.values()),
    ' < '.join(sorted(ENC, key=lambda k: PAPER[k]['mp'])), ' < '.join(sorted(ENC, key=lambda k: ENC[k]))))
for name, h in (('KI-20/16', 4), ('KI-20/64', 4), ('IBE-128/16', 6)):
    S = SETS[name]
    B2 = 2 * h * N * S['p'] * 2
    q = int(ceil(1 + 4 * sqrt((B2 + 1) * 2 * (kappa + log2(2 * N)) * log(2))))
    while not is_prime(q):
        q += 1
    target = 129 + S['T'] + log2(S['p'] / S['w'])
    est = min(0.292 * primal_usvp(h * N, q, h * N, 1.0, 1.0), 0.292 * primal_usvp(h * N, q, (h + 1) * N, 1.0, 1.0))
    print('  summed keys %-11s: ROUGH estimate %.1f, target %.1f, margin %.1f bits' % (name, est, target, est - target))


def primal_bisect(n, q, m_max, s):
    """The condition of primal_usvp with secret and error of the same width, searched by bisection on b."""
    lq = log(q)

    def ok(b):
        ld = log(delta_bkz(b))
        for m in range(max(n // 4, 50), m_max + 1, 16):
            dd = n + m + 1
            if log(s) + 0.5 * log(b) <= (2 * b - dd - 1) * ld + m * lq / dd:
                return True
        return False
    lo, hi = 60, 6000
    while lo < hi:
        mid = (lo + hi) // 2
        if ok(mid):
            hi = mid
        else:
            lo = mid + 1
    return lo


print()
print('=' * 78)
print('PART 10.  Flooding baseline (illustrative adaptation of the guessing-and-flooding proof)')
print('=' * 78)
print('Rules: target 128 + log2(L); narrow noise D_{Z,r} cut at B = ceil(14 r / sqrt(2 pi)); c0 flooded by a uniform')
print('vector in [-B0, B0]^N with B0 = 2^128 N B sqrt(m) beta; q > 4 (B0 + B sqrt(m) beta), least prime q = 5 mod 8;')
print('m\' least with delta_aug (ell = d + 1) and delta_beta at most 2^-128 at eps = 2^-135; seeded A; least d under the')
print('primal count; sigma in {32, 256, 2048, 16384}, chosen for the shortest ciphertext.')
BCUT = int(ceil(14 * SD))


def flood(S, d, sg):
    mp = d + 2
    while True:
        m = mp * N
        # Exact integer arithmetic (a binary64 threshold is off by up to 2^124 at 177 bits).
        # With beta = sqrt(p) sigma sqrt(m) and h = B sigma m:  B sqrt(m) beta = h sqrt(p),
        # B0 = 2^128 N h sqrt(p) rounded up to an integer, and q > 4 (B0 + h sqrt(p)).
        h = BCUT * sg * m
        b0 = isqrt(S['p'] * ((1 << 128) * N * h) ** 2) + 1
        q = 4 * b0 + isqrt(S['p'] * (4 * h) ** 2) + 1
        if log2_delta_aug(q, sg, d + 1, mp, LOG_EPS) <= -128 and S['T'] + log2(N / 2) - KEY_EXP * mp <= -128:
            while not (is_prime(q) and q % 8 == 5):
                q += 1
            if log2_delta_aug(q, sg, d + 1, mp, LOG_EPS) <= -128:   # smoothing re-checked at the selected prime
                return dict(mp=mp, m=m, q=q, d=d, sigma=sg)
        mp += 1


FLOOD = {}
for name, S in SETS.items():
    target = 128 + log2(S['L'])
    best = None
    for sg in (32, 256, 2048, 16384):
        lo, hi = 8, 80
        while lo < hi:
            d = (lo + hi) // 2
            D = flood(S, d, sg)
            if 0.292 * primal_bisect(d * N, D['q'], D['m'], SD) >= target:
                hi = d
            else:
                lo = d + 1
        D = flood(S, lo, sg)
        bits = D['q'].bit_length()
        D['pk'] = S['L'] * lo * N * bits // 8 + 32
        D['ct'] = (D['mp'] + 1) * N * bits // 8
        kb, _ = key_bits(S, sg, D['m'])
        D['uk'] = D['m'] * kb // 8
        D['core'] = 0.292 * primal_bisect(lo * N, D['q'], D['m'], SD)
        print('  %-11s sigma=%5d: d=%d (n=%d) m\'=%d log2 q=%.1f  |mpk| %.1f MiB  ct %.2f MiB  key %.0f KiB' % (
            name, sg, lo, lo * N, D['mp'], log2(D['q']), D['pk'] / MiB, D['ct'] / MiB, D['uk'] / KiB))
        if best is None or D['ct'] < best['ct']:
            best = D
    D = best
    b_full = primal_usvp(D['d'] * N, D['q'], D['m'], SD, SD)          # the unmodified function agrees with the bisection
    assert abs(0.292 * b_full - D['core']) < 1e-9
    Dm = flood(S, D['d'] - 1, D['sigma'])
    below = 0.292 * primal_usvp((D['d'] - 1) * N, Dm['q'], Dm['m'], SD, SD)
    assert below < target <= D['core']
    FLOOD[name] = D
    print('  -> %-11s target %.1f: d=%d (n=%d), m\'=%d, sigma=%d, log2 q=%.0f (%d bits), primal count %.1f (rank d-1: %.1f); '
          '|mpk| %.1f MiB = %.2f GiB, ct %.2f MiB, key %.0f KiB' % (
              name, target, D['d'], D['d'] * N, D['mp'], D['sigma'], ceil(log2(D['q'])), D['q'].bit_length(), D['core'], below,
              D['pk'] / MiB, D['pk'] / 2 ** 30, D['ct'] / MiB, D['uk'] / KiB))
rho6 = sum(exp(-pi * k * k / (r * r)) for k in range(-300, 301))
tail = 2 * sum(exp(-pi * k * k / (r * r)) for k in range(BCUT + 1, 600)) / rho6
D = FLOOD['KI-20/16']
print('  cutoff B = %d: one coefficient of D_{Z,%d} exceeds it with probability 2^%.2f; union over m = %d coefficients: 2^%.2f;'
      % (BCUT, r, log2(tail), D['m'], log2(tail) + log2(D['m'])))
print('  multiplied by L = %d: 2^%.2f.  Whether this multiplication applies depends on where the event enters the reduction.'
      % (SETS['KI-20/16']['L'], log2(tail) + log2(D['m']) + log2(SETS['KI-20/16']['L'])))

print()
print('=' * 78)
print('PART 11.  Integer one-bit baseline of Table 1 (n = 2500, q = 2^57 - 13, m = 36000, uniform secret, error D_{Z,100})')
print('=' * 78)
qI, nI, mI, LI = 2 ** 57 - 13, 2500, 36000, SETS['IBE-128/16']['L']
sI = 100 / sqrt(2 * pi)
bI = primal_usvp(nI, qI, mI - nI, sI, sI)       # normal form: n samples are spent on the secret
print('  |mpk| = (L n + n m) 57 bits = %.2f GiB;  one-bit ciphertext (m + 1) 57 bits = %.4f MiB;  256 of them %.1f MiB;  key (12 bits) %.1f KiB' % (
    (LI * nI + nI * mI) * 57 / 8 / 2 ** 30, (mI + 1) * 57 / 8 / MiB, 256 * (mI + 1) * 57 / 8 / MiB, mI * 12 / 8 / KiB))
print('  primal count: %.1f' % (0.292 * bI))

print()
print('=' * 78)
print('PART 12.  The rank below, and the fixed-modulus instances, under the primal count')
print('=' * 78)
BELOW = {}
for name, S in SETS.items():
    D = PAPER[name]
    Dm = least_mp(S, D['d'] - 1)
    BELOW[name] = Dm
    print('  %-11s d=%d: %.1f (margin over 128: %.1f);  d=%d with its own m\'=%d and q=%d: %.1f, below 128' % (
        name, D['d'], rough(D), rough(D) - 128, Dm['d'], Dm['mp'], Dm['q'], rough(Dm)))
    assert rough(Dm) < 128 <= rough(D)
for name, S in SETS.items():
    D = PAPER[name]
    lw = log2(S['L'] / S['w'])
    if FIXED[name] is not None:
        cols = FIXED[name][0] + 1
        c = 0.292 * primal_usvp(D['d'] * N, D['q'], cols * N, SD, SD)
        print('  %-11s Proposition C.1 at the modulus of Table 3: %d sample columns, primal count %.1f, target %.2f, margin %.1f;'
              ' margin of the reported estimator figure %.1f: %.1f' % (name, cols, c, 128 + lw, c - 128 - lw, EST_REF[name], EST_REF[name] - 128 - lw))
    else:
        print('  %-11s no fixed-modulus comparison: primal count %.1f and reported estimator figure %.1f are below the target %.2f' % (
            name, rough(D), EST_REF[name], 128 + lw))

if '--emit-instances' in sys.argv:
    INST = []
    gauss = dict(secret='gauss', error='gauss', stddev=r / sqrt(2 * pi))

    def add(group, label, n, q, m, target, expect='meet', **kw):
        INST.append(dict(group=group, label=label, n=n, q=q, m=m, target=target, expect=expect, **kw))
    for name, S in SETS.items():
        D = PAPER[name]
        add('main', name + ' (Theorem 4.1)', D['d'] * N, D['q'], D['m'], 128.0, **gauss)
    for name, S in SETS.items():
        Dm = BELOW[name]
        add('below', name + ' with rank d-1 = %d' % Dm['d'], Dm['d'] * N, Dm['q'], Dm['m'], 128.0, expect='below', **gauss)
    for name, S in SETS.items():
        if FIXED[name] is not None:
            D = PAPER[name]
            add('fixed', name + ' (Proposition C.1, modulus of Table 3)', D['d'] * N, D['q'], (FIXED[name][0] + 1) * N,
                128 + log2(S['L'] / S['w']), **gauss)
    for name, h in (('KI-20/16', 4), ('KI-20/64', 4), ('IBE-128/16', 6)):
        S = SETS[name]
        B2 = 2 * h * N * S['p'] * 2
        q = int(ceil(1 + 4 * sqrt((B2 + 1) * 2 * (kappa + log2(2 * N)) * log(2))))
        while not is_prime(q):
            q += 1
        target = 129 + S['T'] + log2(S['p'] / S['w'])
        for cols in (h, h + 1):
            add('summed', '%s summed keys, %d sample columns' % (name, cols), h * N, q, cols * N, target,
                secret='cbd', error='cbd', eta=2)
    for (name, sg), row in MATCH.items():
        lw = log2(SETS[name]['L'] / SETS[name]['w'])
        for kind, x, extra, target in (('Theorem 4.1', row[0], 0, 128.0), ('Proposition C.1', row[1], 1, 128 + lw)):
            add('grid', '%s sigma=%d (%s)' % (name, sg, kind), x[0] * N, x[9], (x[1] + extra) * N, target, **gauss)
    for name, S in SETS.items():
        D = FLOOD[name]
        add('flooding', name + ' (flooding baseline)', D['d'] * N, D['q'], D['m'], 128 + log2(S['L']), **gauss)
    add('integer', 'integer one-bit baseline', nI, qI, mI, 128.0, secret='uniform', error='gauss', stddev=sI)
    with open('estimator_instances.json', 'w') as f:
        json.dump(INST, f, indent=1)
    print('\nwrote estimator_instances.json: %d instances' % len(INST))

