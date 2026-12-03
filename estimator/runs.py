#!/usr/bin/env python3
"""Lattice-estimator runs for the LWE instances of the paper.

Run with the Python of SageMath, with the lattice estimator on the module path:

    python3 params/mbc_params.py --emit-instances          # writes estimator_instances.json
    sage -python estimator/runs.py              # groups main and below
    sage -python estimator/runs.py fixed summed
    sage -python estimator/runs.py grid flooding integer

    python3 estimator/runs.py --selftest        # checks the reporting logic, needs no SageMath

Groups
    main      the three MBC-KEM sets (the estimator table of the paper): n = dN, m = m'N samples,
              secret and error D_{Z,6}; target 128
    below     the same settings with rank d - 1; the least-rank claim needs these to MISS the target
    fixed     Proposition C.1 at the moduli of the parameter table (55 and 67 sample columns)
    summed    the summed-key candidates: centred binomial 2, h and h + 1 sample columns
    grid      the 24 instances of the exploratory grid
    flooding  the three instances of the flooding baseline
    integer   the integer one-bit baseline (uniform secret, error D_{Z,100})

What the script guarantees about its own output
    * It prints the estimator checkout that was imported (path, commit, uncommitted changes),
      the SageMath and Python versions and the arguments.  Keep the complete output as the log.
    * A row is 'ok' only if every required attack (usvp, bdd, dual, dual_hybrid) returned a
      finite cost under every cost model, and the cheapest returned attack under the core-SVP
      model is on the claimed side of the target.  A missing or infinite required attack makes
      the row INCOMPLETE; the exception behind a missing attack is re-raised in isolation and printed.
    * Costs are converted with 256-bit reals, so a cost above 2^1024 stays finite.
    * An unknown group, a group without instances, or any row that is not 'ok' ends the run
      with a non-zero exit status.

STATUS.  The reporting logic is covered by --selftest, with plain Python numbers and with SageMath
numbers.  The calls into the estimator follow the interface documented for LWE.estimate
(params, red_cost_model, deny_list, catch_exceptions).  They have not been executed by the
writer of this script, who had no estimator available.
"""
import json
import math
import os
import subprocess
import sys

REQUIRED = ('usvp', 'bdd', 'dual', 'dual_hybrid')
DENY = ('arora-gb', 'bkw')
GROUPS = ('main', 'below', 'fixed', 'summed', 'grid', 'flooding', 'integer')
DEFAULT_GROUPS = ('main', 'below')
INF = float('inf')


def log2_cost(x):
    """log2 of a cost.  Works for Python ints and floats and for SageMath numbers; never overflows."""
    if x is None:
        return None
    try:
        from sage.all import RealField, oo
        if x == oo or x == -oo:
            return INF
        return float(RealField(256)(x).log2())
    except ImportError:
        pass
    if isinstance(x, float):
        return INF if math.isinf(x) else math.log2(x)
    return math.log2(x)            # exact for Python integers of any size


def judge(per_attack, target, expect):
    """per_attack: dict attack -> log2 cost (float, possibly inf).  Returns (status, cheapest, by, reasons)."""
    reasons = []
    if not per_attack:
        return 'INCOMPLETE', None, None, ['the estimator returned no result']
    for a in REQUIRED:
        if a not in per_attack:
            reasons.append('required attack %s is missing' % a)
        elif per_attack[a] is None or math.isinf(per_attack[a]) or math.isnan(per_attack[a]):
            reasons.append('required attack %s has no finite cost' % a)
    finite = dict((a, c) for a, c in per_attack.items() if c is not None and not math.isinf(c) and not math.isnan(c))
    if not finite:
        return 'INCOMPLETE', None, None, reasons + ['no finite cost at all']
    by = min(finite, key=finite.get)
    cheapest = finite[by]
    if reasons:
        return 'INCOMPLETE', cheapest, by, reasons
    if target is None:
        return 'ok', cheapest, by, []
    if expect == 'meet':
        return ('ok' if cheapest >= target else 'BELOW-TARGET'), cheapest, by, []
    if expect == 'below':
        return ('ok' if cheapest < target else 'NOT-BELOW'), cheapest, by, []
    return 'INCOMPLETE', cheapest, by, ['unknown expectation %r' % (expect,)]


def select(instances, groups):
    unknown = [g for g in groups if g not in GROUPS]
    if unknown:
        raise SystemExit('unknown group(s): %s; known groups: %s' % (', '.join(unknown), ', '.join(GROUPS)))
    chosen = [x for x in instances if x['group'] in groups]
    for g in groups:
        if not any(x['group'] == g for x in chosen):
            raise SystemExit('no instance in group %s; regenerate estimator_instances.json' % g)
    return chosen


def selftest():
    full = {'usvp': 141.3, 'bdd': 142.0, 'dual': 143.7, 'dual_hybrid': 140.8}
    cases = [
        ('complete, meets target', full, 128.0, 'meet', 'ok', 140.8),
        ('complete, misses target', full, 141.0, 'meet', 'BELOW-TARGET', 140.8),
        ('only one surviving method', {'usvp': 141.3}, 128.0, 'meet', 'INCOMPLETE', 141.3),
        ('all infinite', dict((a, INF) for a in REQUIRED), 128.0, 'meet', 'INCOMPLETE', None),
        ('empty result', {}, 128.0, 'meet', 'INCOMPLETE', None),
        ('one required attack infinite', dict(full, dual=INF), 128.0, 'meet', 'INCOMPLETE', 140.8),
        ('extra attack is cheapest', dict(full, bdd_hybrid=130.0), 128.0, 'meet', 'ok', 130.0),
        ('extra attack infinite is ignored', dict(full, bdd_mitm_hybrid=INF), 128.0, 'meet', 'ok', 140.8),
        ('lower rank misses target, as claimed', {'usvp': 115.6, 'bdd': 116.0, 'dual': 117.0, 'dual_hybrid': 115.0}, 128.0, 'below', 'ok', 115.0),
        ('lower rank meets target, claim fails', full, 128.0, 'below', 'NOT-BELOW', 140.8),
        ('a cost of 2^1500 stays finite', dict((a, log2_cost(2 ** 1500)) for a in REQUIRED), 128.0, 'meet', 'ok', 1500.0),
    ]
    bad = 0
    for name, per, target, expect, want, want_cost in cases:
        status, cheapest, by, reasons = judge(per, target, expect)
        good = status == want and (want_cost is None or abs(cheapest - want_cost) < 1e-9)
        bad += not good
        print('%-4s %-40s -> %-13s %s' % ('pass' if good else 'FAIL', name, status, '; '.join(reasons)))
    conv = [('2**1500 (Python int)', 2 ** 1500, 1500.0), ('float inf', INF, INF), ('2.0**140.8', 2.0 ** 140.8, 140.8)]
    try:
        from sage.all import Integer, RealField, oo
        conv += [('Integer(2)**1500 (SageMath)', Integer(2) ** 1500, 1500.0), ('oo (SageMath)', oo, INF),
                 ('RealField(53)(2)**140.8 (SageMath)', RealField(53)(2) ** RealField(53)('140.8'), 140.8)]
        print('SageMath numbers are included in the conversion test')
    except ImportError:
        print('SageMath is not importable here; the conversion test uses Python numbers only')
    for name, x, want in conv:
        got = log2_cost(x)
        good = (got == want) if math.isinf(want) else abs(got - want) < 1e-6
        bad += not good
        print('%-4s log2_cost(%s) = %s' % ('pass' if good else 'FAIL', name, got))
    for groups, should_fail in ((('main',), False), (('nonsense',), True), (('grid',), True)):
        try:
            select([{'group': 'main'}], groups)
            failed = False
        except SystemExit:
            failed = True
        good = failed == should_fail
        bad += not good
        print('%-4s select(%s) %s' % ('pass' if good else 'FAIL', ', '.join(groups), 'is refused' if failed else 'is accepted'))
    print('selftest: %s' % ('all passed' if not bad else '%d FAILED' % bad))
    return 1 if bad else 0


def provenance(estimator_module):
    here = os.path.dirname(os.path.abspath(estimator_module.__file__))
    print('estimator imported from: %s' % here)
    for label, cmd in (('commit', ['git', '-C', here, 'rev-parse', 'HEAD']),
                       ('uncommitted changes', ['git', '-C', here, 'status', '--porcelain'])):
        try:
            out = subprocess.run(cmd, capture_output=True, text=True, timeout=30).stdout.strip()
        except Exception as exc:                    # no git, or not a checkout
            out = 'unavailable (%s)' % exc
        print('estimator %s: %s' % (label, out if out else ('none' if label != 'commit' else 'unavailable')))
    try:
        import sage.version
        print('SageMath %s' % sage.version.version)
    except ImportError:
        print('SageMath version: unavailable')
    print('Python %s' % sys.version.split()[0])
    print('arguments: %s' % ' '.join(sys.argv[1:]))
    print('denied algorithms: %s;  required attacks: %s' % (', '.join(DENY), ', '.join(REQUIRED)))


def main():
    args = [a for a in sys.argv[1:] if not a.startswith('-')]
    if '--selftest' in sys.argv:
        raise SystemExit(selftest())
    path = 'estimator_instances.json'
    for a in sys.argv[1:]:
        if a.startswith('--instances='):
            path = a.split('=', 1)[1]
    with open(path) as f:
        chosen = select(json.load(f), tuple(args) or DEFAULT_GROUPS)

    import estimator
    from estimator import LWE, ND, RC
    provenance(estimator)
    single = {'usvp': LWE.primal_usvp, 'bdd': LWE.primal_bdd, 'dual': LWE.dual, 'dual_hybrid': LWE.dual_hybrid}

    def dist(x, which):
        kind = x[which]
        if kind == 'gauss':
            return ND.DiscreteGaussian(float(x['stddev']))
        if kind == 'cbd':
            return ND.CenteredBinomial(int(x['eta']))
        if kind == 'uniform':
            return ND.UniformMod(int(x['q']))
        raise SystemExit('unknown distribution %r in %s' % (kind, x['label']))

    rows = []
    for x in chosen:
        P = LWE.Parameters(n=int(x['n']), q=int(x['q']), Xs=dist(x, 'secret'), Xe=dist(x, 'error'), m=int(x['m']))
        print('=' * 100)
        print('%s | %s | target %.2f | expected to %s the target' % (x['group'], x['label'], x['target'], x['expect']))
        print(P)
        row = [x['group'], x['label'], x['target'], x['expect']]
        status_all = 'ok'
        for model, kw in (('core-SVP', dict(red_cost_model=RC.ADPS16)), ('default', dict())):
            print('--- cost model: %s' % model)
            try:
                res = LWE.estimate(P, deny_list=DENY, catch_exceptions=True, **kw)
            except Exception as exc:
                print('    LWE.estimate raised %s: %s' % (type(exc).__name__, exc))
                res = {}
            per = dict((str(k), log2_cost(v['rop'])) for k, v in dict(res).items())
            for a in sorted(per):
                print('    %-18s %s' % (a, 'infinite' if math.isinf(per[a]) else '%.1f' % per[a]))
            for a in REQUIRED:
                if a not in per:
                    try:
                        single[a](P, **kw)
                        print('    %-18s missing from LWE.estimate, although the attack runs in isolation' % a)
                    except Exception as exc:
                        print('    %-18s FAILED with %s: %s' % (a, type(exc).__name__, exc))
            # the target applies to the core-SVP model; the default model only has to be complete
            status, cheapest, by, reasons = judge(per, x['target'] if model == 'core-SVP' else None, x['expect'])
            print('    %s: %s%s' % (model, status, ('  (' + '; '.join(reasons) + ')') if reasons else ''))
            if cheapest is not None:
                print('    cheapest: %s, 2^%.1f' % (by, cheapest))
            row += [by, cheapest]
            if status != 'ok':
                status_all = status
        row.append(status_all)
        rows.append(row)

    print('=' * 100)
    print('SUMMARY (log2 of the cost of the cheapest returned attack; classical work factors only)')
    print('%-7s %-52s %7s %-6s %-12s %7s  %-12s %7s  %s' % ('group', 'instance', 'target', 'expect', 'core-SVP by', 'bits', 'default by', 'bits', 'status'))
    for g, lab, tgt, exp, a1, b1, a2, b2, st in rows:
        f = lambda v: '   n/a ' if v is None else '%7.1f' % v
        print('%-7s %-52s %7.2f %-6s %-12s %s  %-12s %s  %s' % (g, lab, tgt, exp, a1, f(b1), a2, f(b2), st))
    failed = [r for r in rows if r[-1] != 'ok']
    print('%d of %d rows are ok' % (len(rows) - len(failed), len(rows)))
    raise SystemExit(1 if failed else 0)


if __name__ == '__main__':
    main()
