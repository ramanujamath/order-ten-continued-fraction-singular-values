"""Check B: Kronecker's limit formula and the seven unit products (Sections 3-4).

* reduced forms and class numbers of D = -40m (Table 1);
* one class per genus;
* genus characters chi(B2), chi(B5) for every factorization D = d^- d^+ (Table 2);
* quadratic class numbers h(d^-), h(d^+), roots of unity, fundamental units e_d;
* exponents of Theorem 3.2 recomputed from scratch and compared with Table 2;
* the identity C(tau_m) = 5 sqrt5 (F(B10)/F(B2))^3 and Kronecker's limit formula, numerically;
* the seven closed forms (Theorem 4.1) to 100 digits.
"""

import sys, os
sys.path.insert(0, os.path.dirname(__file__))
from o10lib import *
from fractions import Fraction
from decimal import getcontext
from math import gcd, isqrt

getcontext().prec = 110

TABLE1 = {
    1: [(1, 10), (2, 5)],
    3: [(1, 30), (2, 15), (3, 10), (5, 6)],
    7: [(1, 70), (2, 35), (5, 14), (7, 10)],
    13: [(1, 130), (2, 65), (5, 26), (10, 13)],
    19: [(1, 190), (2, 95), (5, 38), (10, 19)],
    21: [(1, 210), (2, 105), (3, 70), (5, 42), (6, 35), (7, 30), (10, 21), (14, 15)],
    33: [(1, 330), (2, 165), (3, 110), (5, 66), (6, 55), (10, 33), (11, 30), (15, 22)],
}

# Table 2 of the paper: m -> list of (d-, d+, chi(B2), exponent)
TABLE2 = {
    1: [(-8, 5, -1, Fraction(-3))],
    3: [(-3, 40, -1, Fraction(-1)), (-15, 8, 1, Fraction(3))],
    7: [(-7, 40, 1, Fraction(3)), (-35, 8, -1, Fraction(-3))],
    13: [(-8, 65, 1, Fraction(3)), (-40, 13, -1, Fraction(-3))],
    19: [(-152, 5, -1, Fraction(-9)), (-95, 8, 1, Fraction(12))],
    21: [(-8, 105, 1, Fraction(3, 2)), (-3, 280, -1, Fraction(-1, 2)),
         (-168, 5, -1, Fraction(-3)), (-7, 120, 1, Fraction(3, 2))],
    33: [(-8, 165, -1, Fraction(-3, 2)), (-3, 440, -1, Fraction(-1, 2)),
         (-40, 33, 1, Fraction(3, 2)), (-15, 88, 1, Fraction(3, 2))],
}

# units e_d = (X + Y sqrt d)/2 as printed in the paper
UNITS = {5: (1, 1), 8: (2, 1), 13: (3, 1), 40: (6, 1), 65: (16, 2), 105: (82, 8),
         120: (22, 2), 280: (502, 30), 33: (46, 8), 88: (394, 42), 165: (13, 1), 440: (42, 2)}
# here (X, Y) means (X + Y*sqrt(d))/2 with sqrt(d) the square root of the DISCRIMINANT d;
# e.g. e_40 = 3 + sqrt(10) = (6 + 1*sqrt 40)/2.

print("B1. Fundamental units e_d")
for d, (X, Y) in UNITS.items():
    check(is_fundamental(d), f"{d} is a fundamental discriminant")
    fX, fY = fundamental_unit_brute(d)
    check((fX, fY) == (X, Y), f"e_{d} = ({X} + {Y} sqrt{d})/2 is the fundamental unit (norm {(X*X - d*Y*Y)//4:+d})")


def e_val(d):
    X, Y = UNITS[d]
    return (D(X) + D(Y) * dsqrt(d)) / 2


s5 = dsqrt(5)
check(abs(e_val(5) ** 6 - (9 + 4 * s5)) < D(10) ** -95, "e_5^6 = 9 + 4 sqrt5")
check(abs(e_val(165) ** 3 - (1079 + 84 * dsqrt(165))) < D(10) ** -95, "e_165^3 = 1079 + 84 sqrt165")

print("B2. Class groups of D = -40m (Table 1) and genus counts")
for m, pairs in TABLE1.items():
    Dd = -40 * m
    check(is_fundamental(Dd), f"D = {Dd} is fundamental")
    forms = reduced_forms(Dd)
    check(sorted(forms) == sorted((a, 0, c) for a, c in pairs), f"reduced forms of {Dd} are exactly the listed [a,0,c]")
    t = len(prime_discriminants(Dd))
    check(len(forms) == 2 ** (t - 1), f"h({Dd}) = {len(forms)} = number of genera 2^(t-1), t = {t}")

print("B3. Genus characters, class numbers and exponents (Table 2)")
w_ok = True
cache_h = {}


def h_any(d):
    if d not in cache_h:
        cache_h[d] = class_number_neg(d) if d < 0 else class_number_real(d)[0]
    return cache_h[d]


for m in TABLE1:
    Dd = -40 * m
    h = len(reduced_forms(Dd))
    pd = prime_discriminants(Dd)
    B2 = (2, 0, 5 * m)
    B5 = (5, 0, 2 * m)
    rows = []
    for k in range(1, 2 ** len(pd)):
        sub = [pd[i] for i in range(len(pd)) if k >> i & 1]
        dp = 1
        for x in sub:
            dp *= x
        if dp < 0 or dp == 1:
            continue
        dm = Dd // dp
        # genus character attached to dp: chi(A) = (dp / n), n represented by A, gcd(n, D) = 1
        chi = lambda f: kronecker(dp, represented_coprime(f, Dd))
        # cross-check with the other factor
        chi2 = lambda f: kronecker(dm, represented_coprime(f, Dd))
        assert chi(B2) == chi2(B2) and chi(B5) == chi2(B5)
        # explicit rule (4.3) of the paper
        rule5 = kronecker(dp, 5) if dp % 5 else kronecker(dm, 5)
        rule2 = kronecker(dp, 2) if dp % 2 else kronecker(dm, 2)
        if not (rule5 == chi(B5) and rule2 == chi(B2)):
            check(False, f"m={m}, d+={dp}: rule (4.3) disagrees with the genus character")
        if chi(B5) != -1:
            continue
        hm, hp = h_any(dm), h_any(dp)
        expo = Fraction(12, h) * chi(B2) * Fraction(hm * hp, w_of(dm))
        rows.append((dm, dp, chi(B2), expo))
    check(compose(B2, B5) == reduce_form((10, 0, m)), f"m={m}: b2 * b5 = b10 in Cl({Dd})")
    exp_paper = sorted(TABLE2[m])
    check(sorted(rows) == exp_paper, f"m={m}: contributing (d-,d+,chi(B2),exponent) = {sorted(rows)}")

print("B4. Kronecker limit formula and the eta-quotient identity, numerically")


def F_class(f):
    a, b, c = f
    Dd = b * b - 4 * a * c
    re = D(-b) / (2 * a)
    im = dsqrt(-Dd) / (2 * a)
    q = q_of(re, im)
    # |eta(z)|^2 = |q|^{1/12} |prod|^2
    p = eta_prod(q)
    absq = (-2 * pi() * im).exp()
    return absq ** (D(1) / 12) * cabs2(p) / dsqrt(a)


def C_eta(m):
    rho = (-2 * pi() * dsqrt(D(m) / 10)).exp()
    return qpoch_real(1, 1, rho) ** 6 / (qpoch_real(5, 5, rho) ** 6 * rho)


for m in TABLE1:
    Dd = -40 * m
    lhs = C_eta(m)
    rhs = 5 * s5 * (F_class((10, 0, m)) / F_class((2, 0, 5 * m))) ** 3
    check(abs(lhs / rhs - 1) < D(10) ** -90, f"m={m}: C(tau_m) = 5 sqrt5 (F(B10)/F(B2))^3")
    # Kronecker limit formula for every nontrivial genus character
    forms = reduced_forms(Dd)
    pd = prime_discriminants(Dd)
    logs = {f: F_class(f).ln() for f in forms}
    ok = True
    for k in range(1, 2 ** len(pd)):
        sub = [pd[i] for i in range(len(pd)) if k >> i & 1]
        dp = 1
        for x in sub:
            dp *= x
        if dp < 0 or dp == 1:
            continue
        dm = Dd // dp
        s = sum(kronecker(dp, represented_coprime(f, Dd)) * logs[f] for f in forms)
        X, Y = fundamental_unit_brute(dp)
        lam = D(2 * h_any(dm) * h_any(dp)) / w_of(dm) * ((D(X) + D(Y) * dsqrt(dp)) / 2).ln()
        ok &= abs(s + lam) < D(10) ** -90
    check(ok, f"m={m}: sum_A chi(A) log F(A) = -2 h(d-)h(d+)/w(d-) log eps(d+) for all {2**(len(pd)-1)-1} genus characters")

print("B5. Theorem 4.1: the seven unit products (100 digits)")
e = {d: e_val(d) for d in UNITS}
k = 5 * s5
closed = {
    1: k / e[5] ** 3,
    3: k * e[8] ** 3 / e[40],
    7: k * (e[40] / e[8]) ** 3,
    13: k * (e[65] / e[13]) ** 3,
    19: k * e[8] ** 12 / e[5] ** 9,
    21: k * (e[105] ** 3 * e[120] ** 3 / (e[5] ** 6 * e[280])).sqrt(),
    33: k * (e[33] ** 3 * e[88] ** 3 / (e[165] ** 3 * e[440])).sqrt(),
}
for m, val in closed.items():
    # also rebuild the product directly from Table 2
    prod = k
    for dm, dp, s, ex in TABLE2[m]:
        prod *= (e[dp].ln() * D(ex.numerator) / D(ex.denominator)).exp()
    check(abs(prod / val - 1) < D(10) ** -95, f"m={m}: Table 2 product equals the displayed closed form")
    check(abs(C_eta(m) / val - 1) < D(10) ** -95, f"m={m}: C_m = {str(C_eta(m))[:30]}... matches")

finish("check_B_genus")
