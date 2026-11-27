"""Check C: the two radical evaluations (Sections 5-6).

* class groups of D = -1240 and D = -1560 (reduced forms, element orders, structure);
* Hilbert class polynomials H_D from the reduced forms (high-precision j values,
  rounded to integers with a recorded safety margin);
* E_D(X) = X^{5h} H_D((X^2+250X+3125)^3/X^5);
* P_m = Norm_{F_m/Q}(X^2 - S_m X + B_m) by exact multiquadratic arithmetic,
  the printed coefficients of P_31, and exact divisibility P_m | E_D;
* root isolation in the printed intervals J_m with exact rational arithmetic;
* C_m and the larger root of X^2 - S_m X + B_m both lie in J_m.

Writes the certificate data to verification/data/.
"""

import sys, os
sys.path.insert(0, os.path.dirname(__file__))
from o10lib import *
from fractions import Fraction
from decimal import getcontext, Decimal
from math import isqrt

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
os.makedirs(DATA, exist_ok=True)

getcontext().prec = 300

FORMS = {
    -1240: [(1, 0, 310), (2, 0, 155), (5, 0, 62), (10, 0, 31),
            (11, 6, 29), (11, -6, 29), (17, 16, 22), (17, -16, 22)],
    -1560: [(1, 0, 390), (2, 0, 195), (3, 0, 130), (5, 0, 78), (6, 0, 65),
            (7, 6, 57), (7, -6, 57), (10, 0, 39), (13, 0, 30), (14, 8, 29),
            (14, -8, 29), (15, 0, 26), (17, 2, 23), (17, -2, 23), (19, 6, 21), (19, -6, 21)],
}

print("C1. Class groups")
for Dd, listed in FORMS.items():
    forms = reduced_forms(Dd)
    check(sorted(forms) == sorted(listed), f"reduced forms of {Dd}: {len(forms)} forms as listed")
    ident = reduced_forms(Dd)[0]
    assert ident[0] == 1
    # sanity of composition: identity, inverses, associativity
    ok = all(compose(f, ident) == f for f in forms)
    ok &= all(compose(f, form_inverse(f)) == ident for f in forms)
    ok &= all(compose(compose(f, g), k) == compose(f, compose(g, k))
              for f in forms for g in forms for k in forms[:5])
    check(ok, f"composition on Cl({Dd}) is a group law (identity, inverses, associativity)")
    orders = sorted(form_order(f, ident) for f in forms)
    amb = [f for f in forms if form_order(f, ident) <= 2]
    check(all(f[1] == 0 for f in amb), f"the 2-torsion of Cl({Dd}) is the {len(amb)} forms with b = 0")
    t = len(prime_discriminants(Dd))
    check(len(amb) == 2 ** (t - 1), f"|Cl({Dd})[2]| = {len(amb)} = 2^(t-1), prime discriminants {prime_discriminants(Dd)}")
    check(max(orders) == 4 and len(forms) == 2 * len(amb),
          f"element orders {dict((o, orders.count(o)) for o in set(orders))}: Cl({Dd}) = C4 x C2^{t-2}")

print("C2. Hilbert class polynomials")


def j_value(f):
    a, b, c = f
    Dd = b * b - 4 * a * c
    re = D(-b) / (2 * a)
    im = dsqrt(-Dd) / (2 * a)
    q = q_of(re, im)
    # E4 = 1 + 240 sum sigma3(n) q^n ; Delta = q prod (1-q^n)^24
    E4 = (D(1), D(0))
    qn = (D(1), D(0))
    n = 1
    eps = D(10) ** (-(getcontext().prec + 5))
    while True:
        qn = cmul(qn, q)
        if cabs2(qn) < eps * eps:
            break
        s3 = sum(d ** 3 for d in range(1, n + 1) if n % d == 0)
        E4 = cadd(E4, (240 * s3 * qn[0], 240 * s3 * qn[1]))
        n += 1
    p = eta_prod(q)
    p2 = cmul(p, p)
    p4 = cmul(p2, p2)
    p8 = cmul(p4, p4)
    p24 = cmul(cmul(p8, p8), p8)
    Delta = cmul(q, p24)
    E43 = cmul(cmul(E4, E4), E4)
    return cmul(E43, cinv(Delta))


def hilbert_poly(Dd):
    forms = reduced_forms(Dd)
    poly = [(D(1), D(0))]  # list index = degree, complex coefficients
    for f in forms:
        jv = j_value(f)
        # multiply by (Z - jv)
        new = [(D(0), D(0))] * (len(poly) + 1)
        for i, c in enumerate(poly):
            new[i + 1] = cadd(new[i + 1], c)
            m = cmul(c, jv)
            new[i] = cadd(new[i], (-m[0], -m[1]))
        poly = new
    coeffs = []
    worst = D(0)
    for re, im in poly:
        r = int(re.to_integral_value())
        worst = max(worst, abs(re - r), abs(im))
        coeffs.append(r)
    return coeffs, worst


H = {}
for Dd in FORMS:
    coeffs, worst = hilbert_poly(Dd)
    H[Dd] = coeffs
    check(worst < D(10) ** -100 and coeffs[-1] == 1 and len(coeffs) - 1 == len(FORMS[Dd]),
          f"H_{{{Dd}}}: monic of degree {len(coeffs)-1}, every coefficient within {float(worst):.0e} of an integer")
    with open(os.path.join(DATA, f"hilbert_{-Dd}.txt"), "w") as fh:
        fh.write(f"# Hilbert class polynomial H_D(Z) for D = {Dd}; line k = coefficient of Z^k\n")
        for c in coeffs:
            fh.write(f"{c}\n")
# a simple independent sanity check: H_D(Z) has a real root j(tau_1) > 0 near e^{pi sqrt|D|}
for Dd in FORMS:
    jv = j_value((1, 0, -Dd // 4))
    approx = (pi() * dsqrt(-Dd)).exp()
    check(abs(jv[0] / approx - 1) < D(10) ** -10, f"j(sqrt({Dd})/2) ~ e^(pi sqrt{-Dd}) (largest root)")

print("C3. E_D(X) = X^{5h} H_D((X^2+250X+3125)^3 / X^5)")


def E_poly(Dd):
    Hc = H[Dd]
    h = len(Hc) - 1
    Nq = [3125, 250, 1]
    N3 = pmul(pmul(Nq, Nq), Nq)
    total = [0]
    Npow = [1]
    for k in range(h + 1):
        # term c_k N^k X^{5(h-k)}
        term = [0] * (5 * (h - k)) + [Hc[k] * x for x in Npow]
        total = padd(total, term)
        Npow = pmul(Npow, N3)
    return ptrim(total)


E = {Dd: E_poly(Dd) for Dd in FORMS}
for Dd in FORMS:
    h = len(FORMS[Dd])
    check(len(E[Dd]) - 1 == 6 * h and E[Dd][-1] == 1, f"E_{{{Dd}}} is monic of degree 6h = {6*h}")

print("C4. The norm polynomials P_m")
F31 = (2, 5)
F39 = (2, 5, 13)


def mq(primes, terms):
    """terms: dict  radicand -> integer coefficient"""
    out = MQ(primes)
    for rad, c in terms.items():
        mask = 0
        r = rad
        for i, p in enumerate(primes):
            if r % p == 0:
                mask |= 1 << i
                r //= p
        assert r == 1
        out = out + MQ(primes, {mask: Fraction(c)})
    return out


S31 = mq(F31, {1: 1015960100, 10: 321274800, 5: -454336920, 2: -718369750})
B31 = mq(F31, {1: 1992375, 10: 630000, 5: -891000, 2: -1408750})
S39 = mq(F39, {1: 7492408475, 2: -5297888875, 5: -3350679130, 10: 2369307600,
               13: -2078003250, 26: 1469382000, 65: 929318775, 130: -657122325})
B39 = mq(F39, {1: 3826750, 2: -2704375, 5: -1710250, 10: 1210000,
               13: -1061250, 26: 750000, 65: 474375, 130: -335625})


def norm_poly(S, B, primes):
    k = len(primes)
    poly = [MQ.const(primes, 1)]
    for signs in itertools.product((1, -1), repeat=k):
        quad = [B.conj(signs), -S.conj(signs), MQ.const(primes, 1)]
        new = [MQ(primes) for _ in range(len(poly) + 2)]
        for i, a in enumerate(poly):
            for j_, b in enumerate(quad):
                new[i + j_] = new[i + j_] + a * b
        poly = new
    out = []
    for c in poly:
        assert c.is_rational()
        r = c.rational()
        assert r.denominator == 1
        out.append(int(r))
    return ptrim(out)


P31 = norm_poly(S31, B31, F31)
P39 = norm_poly(S39, B39, F39)
printed31 = [244140625, -7937188281250000, 4044482001804687500, 1477004335606250000,
             199686769435093750, 11816034684850000, 258846848115500, -4063840400, 1]
check(P31 == printed31, "P_31 is monic of degree 8 with the printed integer coefficients")
check(len(P39) == 17 and P39[-1] == 1, "P_39 is a monic integer polynomial of degree 16")
for name, P in (("P31", P31), ("P39", P39)):
    with open(os.path.join(DATA, f"{name}.txt"), "w") as fh:
        fh.write(f"# {name}(X); line k = coefficient of X^k\n")
        for c in P:
            fh.write(f"{c}\n")

for Dd, P, name, deg_q in ((-1240, P31, "P_31", 40), (-1560, P39, "P_39", 80)):
    Q, R = pdivmod(E[Dd], P)
    check(R == [0] and all(c.denominator == 1 for c in Q),
          f"{name} divides E_{{{Dd}}} exactly in Z[X]; quotient has degree {len(Q)-1}")
    check(len(Q) - 1 == deg_q, f"complementary factor has degree {deg_q}")

print("C5. Root isolation in the intervals J_m")
J31 = (Fraction("63741.75861055720432807357246363"), Fraction("63741.75861055720432807357246365"))
J39 = (Fraction("244818.46592045919793001521"), Fraction("244818.46592045919793001522"))
getcontext().prec = 200


def C_eta_interval(m, N, r):
    """C_m from the truncated product with the tail bound of the paper:
    |log(C / truncated)| <= 12 r^{N+1} / ((1-r)(1-r^{N+1})) for 0 < rho < r."""
    rho = (-2 * pi() * dsqrt(D(m) / 10)).exp()
    assert rho < D(r.numerator) / D(r.denominator)
    p = D(1)
    for n in range(1, N + 1):
        p *= ((1 - rho ** n) / (1 - rho ** (5 * n))) ** 6
    p /= rho
    rr = D(r.numerator) / D(r.denominator)
    tail = 12 * rr ** (N + 1) / ((1 - rr) * (1 - rr ** (N + 1)))
    # numerical rounding at 200 digits is far below the widths involved
    lo, hi = p * (-tail).exp() * (1 - D(10) ** -150), p * tail.exp() * (1 + D(10) ** -150)
    return Fraction(str(lo)), Fraction(str(hi))


def sqrt_interval(lo, hi, digits=80):
    sc = 10 ** digits
    a = Fraction(isqrt(int(lo * sc * sc)), sc) if lo > 0 else Fraction(0)
    b = Fraction(isqrt(int(hi * sc * sc) + 1) + 1, sc)
    return a, b


for m, P, Dd, S, B, Jm, (N, r) in ((31, P31, -1240, S31, B31, J31, (10, Fraction(1, 60000))),
                                    (39, P39, -1560, S39, B39, J39, (10, Fraction(1, 60000)))):
    lo, hi = Jm
    # exactly one root of P_m in J_m: sign change + derivative of fixed sign
    s_lo, s_hi = peval(P, lo), peval(P, hi)
    check(s_lo * s_hi < 0, f"m={m}: P_m changes sign on J_m")
    dP = pderiv(P)
    check(poly_nonzero_on(dP, lo, hi), f"m={m}: P_m' has no zero on J_m (so exactly one root there)")
    Q, _ = pdivmod(E[Dd], P)
    Qi = [int(c) for c in Q]
    check(poly_nonzero_on(Qi, lo, hi), f"m={m}: E_D/P_m has no zero on J_m")
    # analytic eta quotient
    clo, chi_ = C_eta_interval(m, N, r)
    check(lo < clo and chi_ < hi, f"m={m}: C_m lies in J_m (truncation N={N}, r={r})")
    # larger root of X^2 - S X + B, outward rounded
    Slo, Shi = S.interval(60)
    disc = S * S - B * 4
    dlo, dhi = disc.interval(60)
    check(dlo > 0, f"m={m}: S_m^2 - 4B_m > 0")
    sqlo, sqhi = sqrt_interval(dlo, dhi)
    rlo, rhi = (Slo + sqlo) / 2, (Shi + sqhi) / 2
    check(lo < rlo and rhi < hi, f"m={m}: (S_m + sqrt(S_m^2 - 4B_m))/2 lies in J_m")
    # the other root is tiny, and the quadratic is irreducible over F_m because the
    # degree of C_m over Q is at least h (see the paper): recorded numerically here
    small = (S.to_decimal() - disc.to_decimal().sqrt()) / 2
    check(D(0) < small < D(1), f"m={m}: the smaller root {float(small):.4e} is in (0,1)")

print("C6. Degree facts")
# conjugates of S, B over F_m: all 2^k quadratics must be distinct, else the norm would be a square
for m, S, B, primes in ((31, S31, B31, F31), (39, S39, B39, F39)):
    pairs = set()
    for signs in itertools.product((1, -1), repeat=len(primes)):
        pairs.add((tuple(sorted(S.conj(signs).c.items())), tuple(sorted(B.conj(signs).c.items()))))
    check(len(pairs) == 2 ** len(primes), f"m={m}: the {2**len(primes)} conjugate quadratics are distinct")
# P_m squarefree: gcd(P, P') = 1 via Euclid over Q
def pgcd(a, b):
    a = [Fraction(x) for x in ptrim(a)]
    b = [Fraction(x) for x in ptrim(b)]
    while any(b):
        _, r = pdivmod(a, b)
        a, b = b, r
    return ptrim(a)
for name, P in (("P_31", P31), ("P_39", P39)):
    g_ = pgcd(P, pderiv(P))
    check(len(g_) == 1, f"{name} is squarefree")

finish("check_C_radicals")
