"""Minimal stand-in for the parts of `sage.all` used by the lattice estimator.

Sage's RR is a 53-bit binary floating-point field with a huge exponent range. We emulate it
with mpmath.mpf at 53 bits of precision (unbounded exponent), and add the few Sage methods
the estimator calls. Division by zero returns +/-inf or nan as in RR.
"""
import math, functools, fractions
import mpmath
from mpmath import mpf
from scipy import optimize as _opt, stats as _stats

mpmath.mp.prec = 53

# ---- Sage-style methods on mpf --------------------------------------------------------
def _n(self, prec=None, digits=None): return self
mpf.n = _n
mpf.numerical_approx = _n
mpf.prec = lambda self: 53
mpf.is_NaN = lambda self: mpmath.isnan(self)
mpf.is_infinity = lambda self: mpmath.isinf(self)
mpf.is_finite = lambda self: mpmath.isfinite(self)
mpf.sqrt = lambda self: sqrt(self)
mpf.log = lambda self, base=None: log(self, base)
mpf.exp = lambda self: exp(self)
mpf.abs = lambda self: abs(self)
mpf.round = lambda self, mode=None: round(self)
mpf.floor = lambda self: floor(self)
mpf.ceil = lambda self: ceil(self)

_div, _rdiv = mpf.__truediv__, mpf.__rtruediv__
def _zdiv(a):
    a = mpf(a)
    if mpmath.isnan(a) or a == 0: return mpmath.nan
    return mpmath.inf if a > 0 else -mpmath.inf
def _truediv(self, other):
    try:
        return _div(self, other)
    except ZeroDivisionError:
        return _zdiv(self)
def _rtruediv(self, other):
    try:
        return _rdiv(self, other)
    except ZeroDivisionError:
        return _zdiv(other)
mpf.__truediv__, mpf.__rtruediv__ = _truediv, _rtruediv

_pow = mpf.__pow__
def _pow_real(self, other):
    r = _pow(self, other)
    return mpmath.nan if isinstance(r, mpmath.mpc) else r
mpf.__pow__ = _pow_real
_rpow = mpf.__rpow__
def _rpow_real(self, other):
    r = _rpow(self, other)
    return mpmath.nan if isinstance(r, mpmath.mpc) else r
mpf.__rpow__ = _rpow_real

import numpy as _np
mpf.__array__ = lambda self, dtype=None, copy=None: _np.array(float(self), dtype=dtype if dtype is not None else float)

class _Int(int):
    """Integer whose float conversion overflows to inf, as for Sage Integers in RR."""
    def __float__(self):
        try:
            return int.__float__(self)
        except OverflowError:
            return math.inf if self > 0 else -math.inf

# ---- constants and fields -------------------------------------------------------------
oo = mpmath.inf
pi = mpf(mpmath.pi)
e = mpf(mpmath.e)
euler_gamma = mpf(mpmath.euler)

class _HP(mpf):
    """mpf whose arithmetic and elementary functions run at a higher working precision
    (emulates elements of Sage's RealField(prec) for prec > 53)."""
    __slots__ = ("_hp",)

def _make(val, prec):
    if isinstance(val, mpmath.mpc):
        return mpmath.nan
    with mpmath.workprec(prec):
        r = mpf.__new__(_HP, val)
    r._hp = prec
    return r

def _prec_of(*xs):
    return max([x._hp for x in xs if isinstance(x, _HP)] or [53])

def _lift(name):
    base = getattr(mpf, name)
    def f(self, other=None):
        prec = _prec_of(self, other)
        a = mpf.__new__(mpf, self) if False else self
        with mpmath.workprec(prec):
            r = base(mpf(self), mpf(other)) if other is not None else base(mpf(self))
        if r is NotImplemented:
            return r
        return _make(r, prec)
    return f

for _name in ("__add__", "__radd__", "__sub__", "__rsub__", "__mul__", "__rmul__",
              "__truediv__", "__rtruediv__", "__pow__", "__rpow__", "__neg__", "__abs__"):
    setattr(_HP, _name, _lift(_name))

def _hpwrap(fn):
    @functools.wraps(fn)
    def g(x, *args):
        if isinstance(x, _HP):
            prec = x._hp
            with mpmath.workprec(prec):
                r = fn(mpf(x), *args)
            return _make(r, prec) if isinstance(r, mpf) else r
        return fn(x, *args)
    return g

class _RealField:
    def __init__(self, prec=53): self._prec = prec
    def __call__(self, x=0):
        if isinstance(x, fractions.Fraction):
            x = mpf(x.numerator) / x.denominator
        if self._prec > 53:
            return _make(x, self._prec)
        return mpf(x)
    def prec(self): return self._prec
    def pi(self): return pi
    def __repr__(self): return "RealField(%d)" % self._prec

def RealField(prec=53): return _RealField(prec)
RR = _RealField(53)
RDF = _RealField(53)

class _IntegerRing:
    def __call__(self, x=0):
        if isinstance(x, int): return x
        if mpmath.isinf(x): return x
        return int(x)
ZZ = _IntegerRing()

class _Rational(fractions.Fraction):
    def round(self, mode=None):
        if mode == "down": return math.floor(self)
        if mode == "up": return math.ceil(self)
        return round(self)
class _RationalField:
    def __call__(self, x): return _Rational(x)
QQ = _RationalField()

def parent(x):
    if isinstance(x, int): return ZZ
    return RR

# ---- functions --------------------------------------------------------------------------
def log(x, base=None):
    x = mpf(x)
    if mpmath.isnan(x) or x < 0: return mpmath.nan
    v = mpmath.log(x)
    if base is not None:
        v = v / mpmath.log(mpf(base))
    return v

def exp(x): return mpmath.exp(mpf(x))

def sqrt(x):
    x = mpf(x)
    if x < 0: return mpmath.nan
    return mpmath.sqrt(x)

def ceil(x):
    if isinstance(x, int): return x
    x = mpf(x)
    if not mpmath.isfinite(x): return x
    return _Int(mpmath.ceil(x))

def floor(x):
    if isinstance(x, int): return x
    x = mpf(x)
    if not mpmath.isfinite(x): return x
    return _Int(mpmath.floor(x))

def round(x, ndigits=None):
    if ndigits is not None: return mpf(__builtins__["round"](float(x), ndigits)) if isinstance(__builtins__, dict) else mpf(__import__("builtins").round(float(x), ndigits))
    if isinstance(x, int): return x
    x = mpf(x)
    if not mpmath.isfinite(x): return x
    return int(mpmath.floor(x + mpf(0.5))) if x >= 0 else -int(mpmath.floor(-x + mpf(0.5)))

def binomial(n, k):
    if isinstance(n, int) and isinstance(k, int):
        if k < 0 or n < 0 or k > n: return 0
        return _Int(math.comb(n, k))
    return mpmath.binomial(mpf(n), mpf(k))

log = _hpwrap(log)
exp = _hpwrap(exp)
sqrt = _hpwrap(sqrt)

def erf(x): return mpmath.erf(mpf(x))
def tanh(x): return mpmath.tanh(mpf(x))
def coth(x): return mpmath.coth(mpf(x))
def zeta(x): return mpmath.zeta(mpf(x))
def prod(it, start=1):
    r = start
    for v in it: r = r * v
    return r

def find_root(f, a, b, xtol=10e-13, rtol=2.0 ** -50, maxiter=100, full_output=False):
    g = lambda t: float(f(t))
    fa, fb = g(a), g(b)
    if fa == 0: return mpf(a)
    if fb == 0: return mpf(b)
    if math.isnan(fa) or math.isnan(fb) or fa * fb > 0:
        raise RuntimeError("f appears to have no zero on the interval")
    try:
        r = _opt.brentq(g, a, b, xtol=xtol, rtol=max(rtol, 4 * 2.2e-16), maxiter=maxiter)
    except (ValueError, RuntimeError) as exc:
        raise RuntimeError(str(exc))
    return mpf(r)

def cached_function(func):
    cache = {}
    @functools.wraps(func)
    def wrapper(*args, **kwds):
        try:
            key = (args, tuple(sorted(kwds.items())))
            hash(key)
        except TypeError:
            return func(*args, **kwds)
        if key not in cache:
            cache[key] = func(*args, **kwds)
        return cache[key]
    wrapper.cache = cache
    return wrapper

class RealDistribution:
    def __init__(self, kind, params):
        if kind == "chisquared":
            self._d = _stats.chi2(float(params))
        elif kind == "beta":
            a, b = params
            self._d = _stats.beta(float(a), float(b))
        elif kind == "gaussian":
            self._d = _stats.norm(scale=float(params))
        else:
            raise NotImplementedError(kind)
    def cum_distribution_function(self, x): return mpf(self._d.cdf(float(x)))
    def distribution_function(self, x): return mpf(self._d.pdf(float(x)))

def line(*a, **k): raise NotImplementedError("plotting is not available in this shim")
def var(*a, **k): raise NotImplementedError("symbolic variables are not available in this shim")
def find_fit(*a, **k): raise NotImplementedError("find_fit is not available in this shim")
def PowerSeriesRing(*a, **k): raise NotImplementedError("PowerSeriesRing (Arora-GB) is not available in this shim")
