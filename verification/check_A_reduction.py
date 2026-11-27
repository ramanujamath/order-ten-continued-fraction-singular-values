"""Check A: the common modular reduction (Section 2 of the paper).

* the four functions I, J, T1, T2 and the eta quotients C, g as q-series;
* the identities used in the proof of Proposition 2.1, to N terms;
* the monotonicity / positivity facts used to choose branches;
* the classical relation between j and C (used in Section 6);
* numerical agreement of Proposition 2.1 with the q-products at several points.
"""

import sys, os
sys.path.insert(0, os.path.dirname(__file__))
from o10lib import *
from fractions import Fraction
from decimal import getcontext

N = 400  # number of q-series coefficients compared

print("A. Modular reduction: q-series identities to", N, "terms")

E1 = euler_series(1, N)
E2 = euler_series(2, N)
E5 = euler_series(5, N)
E10 = euler_series(10, N)

# g = eta(2t)^2 eta(5t)^4 / (eta(t)^4 eta(10t)^2): q-exponent (4+20-4-20)/24 = 0
g = ps_mul(ps_mul(ps_pow(E2, 2, N), ps_pow(E5, 4, N), N),
           ps_mul(ps_pow(E1, -4, N), ps_pow(E10, -2, N), N), N)
check(g[0] == 1 and g[1] == 4, "g = 1 + 4q + ... (integer coefficients)")

# C0 = q*C(tau) = prod ((1-q^n)/(1-q^{5n}))^6
C0 = ps_mul(ps_pow(E1, 6, N), ps_pow(E5, -6, N), N)
# C(2tau) * q^2 = C0(q^2)
C0_2 = [0] * N
for i in range(0, (N + 1) // 2):
    if 2 * i < N:
        C0_2[2 * i] = C0[i]

one = [1] + [0] * (N - 1)
gm1 = ps_add(g, ps_scale(one, -1), N)            # g - 1  (= 4q + ...)
fiveg_m1 = ps_add(ps_scale(g, 5), ps_scale(one, -1), N)  # 5g - 1
qser = ps_shift(one, 1, N)

# (2.3) C(tau) g^2 (g-1) = 5g - 1  <=>  C0 * g^2 * (g-1)/q = 5g-1 ; g-1 = q*h
h = gm1[1:] + [0]
lhs = ps_mul(ps_mul(C0, ps_pow(g, 2, N), N), h, N)
check(lhs[: N - 1] == fiveg_m1[: N - 1], "C(tau) g^2 (g-1) = 5g - 1   [eq. for C in terms of g]")

# C(2tau) g (1-g)^2 = (1-5g)^2  : q^2 C(2t) = C0_2 ; (g-1)^2 = q^2 h^2
lhs = ps_mul(ps_mul(C0_2, g, N), ps_pow(h, 2, N), N)
rhs = ps_pow(fiveg_m1, 2, N)
check(lhs[: N - 2] == rhs[: N - 2], "C(2tau) g (1-g)^2 = (1-5g)^2")

# g^3 C(tau)^2 = C(2tau):  q^2 C^2 = C0^2
lhs = ps_mul(ps_pow(g, 3, N), ps_pow(C0, 2, N), N)
check(lhs == C0_2, "g^3 C(tau)^2 = C(2tau)")

# I = q^{3/4} I0, J = q^{1/4} J0
I0 = ps_mul(ps_mul(qpoch_series(1, 10, N), qpoch_series(9, 10, N), N),
            ps_inv(ps_mul(qpoch_series(4, 10, N), qpoch_series(6, 10, N), N), N), N)
J0 = ps_mul(ps_mul(qpoch_series(2, 10, N), qpoch_series(8, 10, N), N),
            ps_inv(ps_mul(qpoch_series(3, 10, N), qpoch_series(7, 10, N), N), N), N)
R = ps_mul(I0, ps_inv(J0, N), N)        # U = q^{1/2} R
R2 = ps_pow(R, 2, N)                     # u = U^2 = q R2
u_ser = ps_shift(R2, 1, N)

# g (5u - 1) = u - 1
lhs = ps_mul(g, ps_add(ps_scale(u_ser, 5), ps_scale(one, -1), N), N)
rhs = ps_add(u_ser, ps_scale(one, -1), N)
check(lhs == rhs, "g (5U^2 - 1) = U^2 - 1,  U = I/J")

# I^4 + J^{-4} = U^{-2} - 2 + 3 U^2 ; multiply by q:
#   q^4 I0^4 + J0^{-4} = R^{-2} - 2q + 3 q^2 R^2
lhs = ps_add(ps_shift(ps_pow(I0, 4, N), 4, N), ps_pow(J0, -4, N), N)
rhs = ps_add(ps_add(ps_pow(R, -2, N), ps_scale(qser, -2), N), ps_shift(ps_scale(R2, 3), 2, N), N)
check(lhs == rhs, "I^4 + J^{-4} = U^{-2} - 2 + 3U^2")

# A_r = P_r(q^2)/P_r(q)^2
def P(r, scale):
    return ps_mul(qpoch_series(r, 5, N, scale), qpoch_series(5 - r, 5, N, scale), N)

A1 = ps_mul(P(1, 2), ps_pow(P(1, 1), -2, N), N)
A2 = ps_mul(P(2, 2), ps_pow(P(2, 1), -2, N), N)
# alternative form from [Aricheta-Guadalupe]: (-q^r;q^5)(-q^{5-r};q^5)/((q^r;q^5)(q^{5-r};q^5))
def minus_poch(r):
    # prod_{n>=0} (1 + q^{r+5n})
    out = [1] + [0] * (N - 1)
    e = r
    while e < N:
        f = [0] * N
        f[0] = 1
        f[e] = 1
        out = ps_mul(out, f, N)
        e += 5
    return out
for r, A in ((1, A1), (2, A2)):
    alt = ps_mul(ps_mul(minus_poch(r), minus_poch(5 - r), N), ps_inv(P(r, 1), N), N)
    check(alt == A, f"A_{r} = P_{r}(q^2)/P_{r}(q)^2 equals the (-q^r;q^5) product form of [1]")

lhs = ps_mul(ps_pow(A1, 2, N), ps_pow(A2, 2, N), N)
check(lhs == g, "A_1^2 A_2^2 = g")
lhs = ps_add(ps_pow(A1, 4, N), ps_pow(A2, 4, N), N)
ginv = ps_inv(g, N)
rhs = ps_add(ps_add(ginv, ps_scale(one, -2), N), ps_scale(g, 3), N)
check(lhs == rhs, "A_1^4 + A_2^4 = g^{-1} - 2 + 3g")

# j C^5 = (C^2 + 250 C + 3125)^3 ; with j = q^{-1} j0, C = q^{-1} C0:
#   j0 C0^5 = (C0^2 + 250 q C0 + 3125 q^2)^3
E4 = [1] + [240 * sum(d ** 3 for d in range(1, n + 1) if n % d == 0) for n in range(1, N)]
j0 = ps_mul(ps_pow(E4, 3, N), ps_pow(E1, -24, N), N)
lhs = ps_mul(j0, ps_pow(C0, 5, N), N)
inner = ps_add(ps_add(ps_pow(C0, 2, N), ps_shift(ps_scale(C0, 250), 1, N), N),
               ps_shift(ps_scale(one, 3125), 2, N), N)
check(lhs == ps_pow(inner, 3, N), "j = (C^2 + 250C + 3125)^3 / C^5")

print("A. Branch facts")
# factorwise: (1+x)(1-x^5) - (1-x)(1+x^5) = 2x(1 - x^4)
xs = [Fraction(k, 97) for k in range(1, 97)]
check(all((1 + x) * (1 - x ** 5) - (1 - x) * (1 + x ** 5) == 2 * x * (1 - x ** 4) for x in xs),
      "(1+x)(1-x^5) - (1-x)(1+x^5) = 2x(1-x^4), so g(iy) > 1")
# derivative of (5g-1)/(g^2(g-1))
def fC(G):
    return (5 * G - 1) / (G * G * (G - 1))
def dfC(G):
    return -2 * (5 * G * G - 4 * G + 1) / (G ** 3 * (G - 1) ** 2)
ok = True
for G in [Fraction(1) + Fraction(k, 13) for k in range(1, 200)]:
    hstep = Fraction(1, 10 ** 12)
    num = (fC(G + hstep) - fC(G - hstep)) / (2 * hstep)
    ok &= abs(num - dfC(G)) < Fraction(1, 10 ** 6)
check(ok, "d/dG (5G-1)/(G^2(G-1)) = -2(5G^2-4G+1)/(G^3(G-1)^2) < 0")
# H - 2u = (1-u)^2/u > 0, u in (0, 1/5)
check(all(1 / u - 2 + 3 * u - 2 * u == (1 - u) ** 2 / u for u in [Fraction(k, 1000) for k in range(1, 200)]),
      "H - 2u = (1-u)^2/u > 0, so the two roots for J^4 never collide")
# (h1^2+h2^2)^2 and (h1^2-h2^2)^2
for G in [Fraction(3, 2), Fraction(17, 5), Fraction(101, 7)]:
    V2 = (1 / G - 2 + 3 * G) + 2 * G
    E2_ = (1 / G - 2 + 3 * G) - 2 * G
    check(V2 == 5 * G + 1 / G - 2 and E2_ == (G - 1) ** 2 / G, f"V^2, E^2 identities at G={G}")

print("A. Proposition 2.1 against the q-products (numerically, 100 digits)")
getcontext().prec = 110


def products(q):
    I = q ** (D(3) / 4) * qpoch_real(1, 10, q) * qpoch_real(9, 10, q) / (qpoch_real(4, 10, q) * qpoch_real(6, 10, q))
    J = q ** (D(1) / 4) * qpoch_real(2, 10, q) * qpoch_real(8, 10, q) / (qpoch_real(3, 10, q) * qpoch_real(7, 10, q))
    T = []
    for r in (1, 2):
        A = qpoch_real(2 * r, 10, q) * qpoch_real(10 - 2 * r, 10, q) / (qpoch_real(r, 5, q) * qpoch_real(5 - r, 5, q)) ** 2
        T.append((A - 1) / (A + 1))
    return [I, J, T[0], T[1]]


def C_of_q(q):
    return qpoch_real(1, 1, q) ** 6 / (qpoch_real(5, 5, q) ** 6 * q)


def prop21(C):
    f = lambda G: C * G ** 3 - C * G ** 2 - 5 * G + 1
    lo, hi = D(1), D(2)
    while f(hi) < 0:
        hi *= 2
    for _ in range(450):
        mid = (lo + hi) / 2
        if f(mid) < 0:
            lo = mid
        else:
            hi = mid
    G = (lo + hi) / 2
    u = (G - 1) / (5 * G - 1)
    H = 1 / u - 2 + 3 * u
    V = (5 * G + 1 / G - 2).sqrt()
    E = (G - 1) / G.sqrt()
    J = (2 / (H + (H * H - 4 * u * u).sqrt())) ** (D(1) / 4)
    I = u.sqrt() * J
    hp, hm = ((V + E) / 2).sqrt(), ((V - E) / 2).sqrt()
    return [I, J, (hp - 1) / (hp + 1), (hm - 1) / (hm + 1)], G


worst = D(0)
for y in ["0.05", "0.1", "0.2", "0.31622776601683793", "0.5", "1", "1.5", "2.5"]:
    q = (-2 * pi() * D(y)).exp()
    a = products(q)
    b, G = prop21(C_of_q(q))
    err = max(abs(x - z) / abs(x) for x, z in zip(a, b))
    worst = max(worst, err)
    # G is the value of g, which must exceed 1
    gval = (qpoch_real(2, 2, q) ** 2 * qpoch_real(5, 5, q) ** 4) / (qpoch_real(1, 1, q) ** 4 * qpoch_real(10, 10, q) ** 2)
    check(abs(gval - G) < D(10) ** -90 and G > 1, f"y={y}: root G>1 equals g(iy)")
check(worst < D(10) ** -90, f"I, J, T1, T2 from Proposition 2.1 match the products (max rel. err {float(worst):.1e})")

finish("check_A_reduction")
