"""Shared helpers for the verification scripts (Python standard library only).

Contents
--------
* high-precision real/complex arithmetic with ``decimal`` (pi, exp, log, cos, sin)
* truncated power series with integer coefficients
* binary quadratic forms: reduction, composition, reduced-form enumeration
* exact arithmetic in multiquadratic fields Q(sqrt p1, ..., sqrt pk)
* integer polynomials: multiplication, exact division, evaluation at Fractions
"""

from decimal import Decimal as D, getcontext, localcontext
from fractions import Fraction
from math import gcd, isqrt
import itertools
import sys

getcontext().prec = 140

# ----------------------------------------------------------------------
# reporting
# ----------------------------------------------------------------------

_results = {"pass": 0, "fail": 0}


def check(cond, msg):
    if cond:
        _results["pass"] += 1
        print("  [ok]  " + msg)
    else:
        _results["fail"] += 1
        print("  [FAIL] " + msg)


def summary(name):
    p, f = _results["pass"], _results["fail"]
    print(f"{name}: {p} passed, {f} failed")
    return f == 0


def finish(name):
    ok = summary(name)
    sys.exit(0 if ok else 1)


# ----------------------------------------------------------------------
# high-precision reals
# ----------------------------------------------------------------------

_pi_cache = {}


def pi():
    prec = getcontext().prec
    if prec in _pi_cache:
        return _pi_cache[prec]
    with localcontext() as ctx:
        ctx.prec = prec + 10
        # Machin: pi = 16 atan(1/5) - 4 atan(1/239)
        def atan_inv(n):
            n = D(n)
            x = 1 / n
            x2 = x * x
            s, term, k = D(0), x, 0
            eps = D(10) ** (-(prec + 8))
            while abs(term) > eps:
                s += term / (2 * k + 1) if k % 2 == 0 else -term / (2 * k + 1)
                term *= x2
                k += 1
            return s
        val = 16 * atan_inv(5) - 4 * atan_inv(239)
    val = +val
    _pi_cache[prec] = val
    return val


def cos_sin(x):
    """cos(x), sin(x) for a Decimal x (Taylor series after reduction mod 2pi)."""
    with localcontext() as ctx:
        ctx.prec += 10
        tp = 2 * pi()
        x = x - tp * (x / tp).to_integral_value()
        c, s = D(0), D(0)
        term = D(1)
        k = 0
        eps = D(10) ** (-(ctx.prec))
        while True:
            # term = x^k / k!
            if k % 4 == 0:
                c += term
            elif k % 4 == 1:
                s += term
            elif k % 4 == 2:
                c -= term
            else:
                s -= term
            k += 1
            term = term * x / k
            if abs(term) < eps and k > 4:
                break
    return +c, +s


def dsqrt(x):
    return D(x).sqrt()


# complex numbers as pairs of Decimals
def cmul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def cadd(a, b):
    return (a[0] + b[0], a[1] + b[1])


def cinv(a):
    n = a[0] * a[0] + a[1] * a[1]
    return (a[0] / n, -a[1] / n)


def cabs2(a):
    return a[0] * a[0] + a[1] * a[1]


def q_of(re_tau, im_tau):
    """q = exp(2 pi i tau) as a complex pair, tau = re + i im (Decimals)."""
    r = (-2 * pi() * im_tau).exp()
    c, s = cos_sin(2 * pi() * re_tau)
    return (r * c, r * s)


def eta_prod(q, nmax=None):
    """prod_{n>=1} (1 - q^n) for complex pair q (without the q^(1/24))."""
    eps = D(10) ** (-(getcontext().prec + 5))
    p = (D(1), D(0))
    qn = q
    n = 1
    while True:
        p = cmul(p, (1 - qn[0], -qn[1]))
        if cabs2(qn) < eps * eps:
            break
        qn = cmul(qn, q)
        n += 1
        if nmax and n > nmax:
            break
    return p


def qpoch_real(a_exp, step, q):
    """prod_{n>=0} (1 - q^(a_exp + step*n)) for a real Decimal 0<q<1."""
    eps = D(10) ** (-(getcontext().prec + 5))
    p = D(1)
    t = q ** a_exp
    qs = q ** step
    while t > eps:
        p *= 1 - t
        t *= qs
    return p


# ----------------------------------------------------------------------
# truncated power series with integer (or Fraction) coefficients
# ----------------------------------------------------------------------

def ps_mul(a, b, N):
    c = [0] * N
    for i, x in enumerate(a[:N]):
        if x:
            for j, y in enumerate(b[: N - i]):
                if y:
                    c[i + j] += x * y
    return c


def ps_inv(a, N):
    """inverse of a power series with a[0] = +-1 (integer output)."""
    assert a[0] in (1, -1)
    b = [0] * N
    b[0] = a[0]
    for n in range(1, N):
        s = 0
        for k in range(1, min(n, len(a) - 1) + 1):
            s += a[k] * b[n - k]
        b[n] = -s * a[0]
    return b


def ps_pow(a, e, N):
    if e < 0:
        return ps_pow(ps_inv(a, N), -e, N)
    r = [1] + [0] * (N - 1)
    base = a[:N] + [0] * (N - len(a[:N]))
    while e:
        if e & 1:
            r = ps_mul(r, base, N)
        e >>= 1
        if e:
            base = ps_mul(base, base, N)
    return r


def ps_add(a, b, N):
    return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(N)]


def ps_scale(a, c):
    return [c * x for x in a]


def ps_shift(a, k, N):
    """multiply by q^k (k >= 0)."""
    return ([0] * k + a)[:N]


def qpoch_series(a, step, N, scale=1):
    """series of prod_{n>=0} (1 - q^{scale*(a+step*n)}) truncated at q^N."""
    r = [1] + [0] * (N - 1)
    e = scale * a
    while e < N:
        f = [0] * N
        f[0] = 1
        if e < N:
            f[e] = -1
        r = ps_mul(r, f, N)
        e += scale * step
    return r


def euler_series(k, N):
    """prod_{n>=1} (1 - q^{k n}) truncated at q^N."""
    return qpoch_series(1, 1, N, scale=k)


# ----------------------------------------------------------------------
# binary quadratic forms
# ----------------------------------------------------------------------

def is_fundamental(d):
    if d == 1 or d == 0:
        return False
    if d % 4 == 1:
        return squarefree(d)
    if d % 4 == 0:
        e = d // 4
        return e % 4 in (2, 3) and squarefree(e)
    return False


def squarefree(n):
    n = abs(n)
    p = 2
    while p * p <= n:
        if n % (p * p) == 0:
            return False
        p += 1
    return True


def reduce_form(f):
    a, b, c = f
    while True:
        if c < a or (c == a and b < 0):
            a, b, c = c, -b, a
            continue
        if b > a or b <= -a:
            # translate: b -> b' with -a < b' <= a, b' = b mod 2a
            k = (a - b) // (2 * a)
            b2 = b + 2 * a * k
            c = (b2 * b2 - (b * b - 4 * a * c)) // (4 * a)
            b = b2
            continue
        if a == c and b < 0:
            b = -b
            continue
        return (a, b, c)


def reduced_forms(Dd):
    """all reduced primitive positive definite forms of discriminant Dd < 0."""
    out = []
    a = 1
    while 3 * a * a <= -Dd:
        for b in range(-a + 1, a + 1):
            if (b * b - Dd) % (4 * a):
                continue
            c = (b * b - Dd) // (4 * a)
            if c < a:
                continue
            if c == a and b < 0:
                continue
            if gcd(gcd(a, abs(b)), c) != 1:
                continue
            out.append((a, b, c))
        a += 1
    return out


def class_number_neg(d):
    return len(reduced_forms(d))


def w_of(d):
    return {-3: 6, -4: 4}.get(d, 2)


def compose(f, g):
    """Dirichlet/Shanks composition of primitive forms of equal discriminant."""
    # Cohen, A Course in Computational Algebraic Number Theory, Alg. 5.4.7
    a1, b1, c1 = f
    a2, b2, c2 = g
    Dd = b1 * b1 - 4 * a1 * c1
    assert Dd == b2 * b2 - 4 * a2 * c2
    if a1 > a2:
        a1, b1, c1, a2, b2, c2 = a2, b2, c2, a1, b1, c1

    def egcd(x, y):
        # returns (g, u, v) with u*x + v*y = g >= 0
        if y == 0:
            return (abs(x), 1 if x >= 0 else -1, 0)
        g_, u, v = egcd(y, x % y)
        return (g_, v, u - (x // y) * v)

    s = (b1 + b2) // 2
    n = b2 - s
    if a2 % a1 == 0:
        y1, d = 0, a1
    else:
        d, u, v = egcd(a2, a1)
        y1 = u
    if s % d == 0:
        y2, x2, d1 = -1, 0, d
    else:
        d1, x2, y2 = egcd(s, d)
        y2 = -y2
    v1 = a1 // d1
    v2 = a2 // d1
    r = (y1 * y2 * n - x2 * c2) % v1
    b3 = b2 + 2 * v2 * r
    a3 = v1 * v2
    c3 = (b3 * b3 - Dd) // (4 * a3)
    return reduce_form((a3, b3, c3))


def form_inverse(f):
    return reduce_form((f[0], -f[1], f[2]))


def form_order(f, ident):
    g = f
    k = 1
    while g != ident:
        g = compose(g, f)
        k += 1
    return k


def represented_coprime(f, M, bound=60):
    """some positive integer represented by f and coprime to M."""
    a, b, c = f
    for x in range(0, bound):
        for y in range(-bound, bound):
            if gcd(x, y) != 1:
                continue
            n = a * x * x + b * x * y + c * y * y
            if n > 0 and gcd(n, M) == 1:
                return n
    raise ValueError("no coprime value found")


def kronecker(a, n):
    """Kronecker symbol (a/n) for n > 0."""
    assert n > 0
    res = 1
    # factor out 2s
    while n % 2 == 0:
        n //= 2
        if a % 2 == 0:
            return 0
        if a % 8 in (3, 5):
            res = -res
    # Jacobi (a/n), n odd
    a %= n
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                res = -res
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            res = -res
        a %= n
    return res if n == 1 else 0


def prime_discriminants(Dd):
    """factor fundamental discriminant Dd into prime discriminants."""
    out = []
    n = abs(Dd)
    m = n
    if m % 2 == 0:
        while m % 2 == 0:
            m //= 2
    p = 3
    odd = []
    mm = m
    while p * p <= mm:
        while mm % p == 0:
            odd.append(p)
            mm //= p
        p += 2
    if mm > 1:
        odd.append(mm)
    for p in odd:
        out.append(p if p % 4 == 1 else -p)
    prod_odd = 1
    for x in out:
        prod_odd *= x
    if n % 2 == 0:
        two = Dd // prod_odd
        assert two in (-4, 8, -8)
        out.insert(0, two)
    assert eval("*".join(map(str, out))) == Dd if out else True
    return out


# ----------------------------------------------------------------------
# real quadratic fields: fundamental units and class numbers
# ----------------------------------------------------------------------

def fundamental_unit(d):
    """smallest unit (x + y sqrt d)/2 > 1 of the order of discriminant d>0,
    returned as (x, y) with x^2 - d y^2 = +-4."""
    # continued fraction of (sqrt d)/2-ish: brute force via cf of omega
    # Use the standard algorithm: cf expansion of (b + sqrt d)/2.
    b = d % 2
    P, Q = b, 2
    # expansion of (P + sqrt d)/Q
    a0 = (P + isqrt(d)) // Q
    p_prev, p = 1, a0
    q_prev, q = 0, 1
    P, Q = P, Q
    # iterate
    Pn = a0 * Q - P
    Qn = (d - Pn * Pn) // Q
    P, Q = Pn, Qn
    convs = [(p, q)]
    for _ in range(10000):
        a = (P + isqrt(d)) // Q
        p_prev, p = p, a * p + p_prev
        q_prev, q = q, a * q + q_prev
        # candidate unit: x + y*omega with omega = (b + sqrt d)/2 ... test directly
        # unit eps = p - q*omegabar style; just test norm
        for (xx, yy) in [(p, q)]:
            # element xx + yy*(b+sqrt d)/2 = (2xx + b*yy + yy sqrt d)/2
            X = 2 * xx + b * yy
            Y = yy
            # sign convention: we want X - Y*... ; test both
            n = X * X - d * Y * Y
            if n in (4, -4):
                return (X, Y)
            X2 = 2 * xx - b * yy
            n2 = X2 * X2 - d * Y * Y
            if n2 in (4, -4):
                return (X2, Y)
        Pn = a * Q - P
        Qn = (d - Pn * Pn) // Q
        P, Q = Pn, Qn
    raise RuntimeError


def fundamental_unit_brute(d, ymax=10 ** 6):
    """smallest (X, Y), Y >= 1, with X^2 - d Y^2 = +-4 (unit (X + Y sqrt d)/2)."""
    for Y in range(1, ymax):
        for s in (-4, 4):
            t = d * Y * Y + s
            if t > 0:
                X = isqrt(t)
                if X * X == t:
                    return (X, Y)
    raise RuntimeError


def L1_real(d):
    """L(1, chi_d) for a fundamental d > 0 via the finite formula
    L(1,chi) = -(1/sqrt d) sum_{a=1}^{d-1} chi(a) log sin(pi a / d)."""
    s = D(0)
    pd = pi() / d
    for a in range(1, d):
        ch = kronecker(d, a)
        if ch:
            _, sn = cos_sin(pd * a)
            s += ch * sn.ln()
    return -s / dsqrt(d)


def class_number_real(d):
    X, Y = fundamental_unit_brute(d)
    eps = (D(X) + D(Y) * dsqrt(d)) / 2
    h = dsqrt(d) * L1_real(d) / (2 * eps.ln())
    hr = int(h.to_integral_value())
    assert abs(h - hr) < D(10) ** -30, (d, h)
    return hr, (X, Y)


# ----------------------------------------------------------------------
# multiquadratic fields
# ----------------------------------------------------------------------

class MQ:
    """element of Q(sqrt p for p in primes): dict mask -> Fraction.
    basis element for mask S is sqrt(prod_{i in S} primes[i])."""

    def __init__(self, primes, coeffs=None):
        self.primes = tuple(primes)
        self.c = dict(coeffs or {})

    def _new(self, c):
        return MQ(self.primes, {k: v for k, v in c.items() if v})

    @classmethod
    def const(cls, primes, x):
        return cls(primes, {0: Fraction(x)})

    def __add__(self, o):
        if not isinstance(o, MQ):
            o = MQ.const(self.primes, o)
        c = dict(self.c)
        for k, v in o.c.items():
            c[k] = c.get(k, 0) + v
        return self._new(c)

    __radd__ = __add__

    def __neg__(self):
        return self._new({k: -v for k, v in self.c.items()})

    def __sub__(self, o):
        return self + (-o if isinstance(o, MQ) else MQ.const(self.primes, -o))

    def __mul__(self, o):
        if not isinstance(o, MQ):
            return self._new({k: v * o for k, v in self.c.items()})
        c = {}
        for k1, v1 in self.c.items():
            for k2, v2 in o.c.items():
                common = k1 & k2
                f = 1
                for i, p in enumerate(self.primes):
                    if common >> i & 1:
                        f *= p
                k = k1 ^ k2
                c[k] = c.get(k, 0) + v1 * v2 * f
        return self._new(c)

    __rmul__ = __mul__

    def conj(self, signs):
        """apply sqrt(p_i) -> signs[i] sqrt(p_i)."""
        c = {}
        for k, v in self.c.items():
            s = 1
            for i in range(len(self.primes)):
                if k >> i & 1:
                    s *= signs[i]
            c[k] = v * s
        return self._new(c)

    def is_rational(self):
        return all(k == 0 for k in self.c)

    def rational(self):
        assert self.is_rational()
        return self.c.get(0, Fraction(0))

    def to_decimal(self):
        s = D(0)
        for k, v in self.c.items():
            f = 1
            for i, p in enumerate(self.primes):
                if k >> i & 1:
                    f *= p
            s += D(v.numerator) / D(v.denominator) * dsqrt(f)
        return s

    def interval(self, prec_digits=60):
        """outward-rounded enclosure [lo, hi] as Fractions."""
        lo = Fraction(0)
        hi = Fraction(0)
        scale = 10 ** prec_digits
        for k, v in self.c.items():
            f = 1
            for i, p in enumerate(self.primes):
                if k >> i & 1:
                    f *= p
            r = isqrt(f * scale * scale)  # floor(sqrt(f)*scale)
            if r * r == f * scale * scale:
                slo = shi = Fraction(r, scale)
            else:
                slo, shi = Fraction(r, scale), Fraction(r + 1, scale)
            if v >= 0:
                lo += v * slo
                hi += v * shi
            else:
                lo += v * shi
                hi += v * slo
        return lo, hi


# ----------------------------------------------------------------------
# integer polynomials (lists, index = degree)
# ----------------------------------------------------------------------

def pmul(a, b):
    c = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                c[i + j] += x * y
    return c


def padd(a, b):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)]


def ptrim(a):
    a = list(a)
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def pdivmod(a, b):
    """division of integer polys, b monic or exact; returns (q, r) over Fractions."""
    a = [Fraction(x) for x in ptrim(a)]
    b = [Fraction(x) for x in ptrim(b)]
    q = [Fraction(0)] * max(1, len(a) - len(b) + 1)
    r = a[:]
    while len(r) >= len(b) and any(r):
        k = len(r) - len(b)
        t = r[-1] / b[-1]
        q[k] = t
        for i, y in enumerate(b):
            r[i + k] -= t * y
        r.pop()
        r = ptrim(r) if r else [Fraction(0)]
        if len(r) < len(b):
            break
    return q, ptrim(r)


def peval(a, x):
    s = 0
    for c in reversed(a):
        s = s * x + c
    return s


def pderiv(a):
    return [i * a[i] for i in range(1, len(a))] or [0]


def peval_interval(a, lo, hi):
    """crude rigorous enclosure of a(x) for x in [lo, hi] (Fractions),
    via interval Horner."""
    rlo, rhi = Fraction(0), Fraction(0)
    for c in reversed(a):
        prods = [rlo * lo, rlo * hi, rhi * lo, rhi * hi]
        rlo, rhi = min(prods) + c, max(prods) + c
    return rlo, rhi


def ptaylor(a, x0):
    """coefficients of a(x0 + t) in t (exact)."""
    n = len(a)
    b = [Fraction(c) for c in a]
    out = []
    for _ in range(n):
        # synthetic division by (x - x0)
        rem = Fraction(0)
        q = []
        for c in reversed(b):
            rem = rem * x0 + c
            q.append(rem)
        out.append(q[-1])
        b = list(reversed(q[:-1]))
        if not b:
            break
    return out


def poly_nonzero_on(a, lo, hi):
    """prove a(x) != 0 for all x in [lo,hi] using a Taylor expansion at the midpoint:
    |a(m+t) - a(m)| <= sum_{k>=1} |c_k| r^k  with r = (hi-lo)/2."""
    m = (lo + hi) / 2
    r = (hi - lo) / 2
    cs = ptaylor(a, m)
    tail = sum(abs(c) * r ** k for k, c in enumerate(cs) if k >= 1)
    return abs(cs[0]) > tail
