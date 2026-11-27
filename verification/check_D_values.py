"""Check D: the thirty-six values (Theorem 7.1).

For each of the nine parameters m, take the exact value of C_m from Table 3
(unit products for seven m, quadratic radicals for m = 31, 39), feed it into
Proposition 2.1, and compare the resulting I, J, T1, T2 with the defining
infinite products at q_m = exp(-2 pi sqrt(m/10)).  Writes the 36 values to
data/values.txt (60 significant digits).
"""

import sys, os
sys.path.insert(0, os.path.dirname(__file__))
from o10lib import *
from decimal import getcontext

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
os.makedirs(DATA, exist_ok=True)
getcontext().prec = 160

s = dsqrt
eps = {5: (1 + s(5)) / 2, 8: 1 + s(2), 13: (3 + s(13)) / 2, 40: 3 + s(10), 65: 8 + s(65),
       105: 41 + 4 * s(105), 120: 11 + 2 * s(30), 280: 251 + 30 * s(70), 33: 23 + 4 * s(33),
       88: 197 + 42 * s(22), 165: (13 + s(165)) / 2, 440: 21 + 2 * s(110)}
k = 5 * s(5)
S31 = 1015960100 + 321274800 * s(10) - 454336920 * s(5) - 718369750 * s(2)
B31 = 1992375 + 630000 * s(10) - 891000 * s(5) - 1408750 * s(2)
S39 = (7492408475 - 5297888875 * s(2) - 3350679130 * s(5) + 2369307600 * s(10)
       - 2078003250 * s(13) + 1469382000 * s(26) + 929318775 * s(65) - 657122325 * s(130))
B39 = (3826750 - 2704375 * s(2) - 1710250 * s(5) + 1210000 * s(10)
       - 1061250 * s(13) + 750000 * s(26) + 474375 * s(65) - 335625 * s(130))
C = {
    1: k / eps[5] ** 3,
    3: k * eps[8] ** 3 / eps[40],
    7: k * (eps[40] / eps[8]) ** 3,
    13: k * (eps[65] / eps[13]) ** 3,
    19: k * eps[8] ** 12 / eps[5] ** 9,
    21: k * (eps[105] ** 3 * eps[120] ** 3 / (eps[5] ** 6 * eps[280])).sqrt(),
    31: (S31 + (S31 * S31 - 4 * B31).sqrt()) / 2,
    33: k * (eps[33] ** 3 * eps[88] ** 3 / (eps[165] ** 3 * eps[440])).sqrt(),
    39: (S39 + (S39 * S39 - 4 * B39).sqrt()) / 2,
}


def prop21(Cv):
    f = lambda x: Cv * x ** 3 - Cv * x ** 2 - 5 * x + 1
    lo, hi = D(1), D(2)
    while f(hi) < 0:
        hi *= 2
    for _ in range(600):
        mid = (lo + hi) / 2
        if f(mid) < 0:
            lo = mid
        else:
            hi = mid
    g = (lo + hi) / 2
    u = (g - 1) / (5 * g - 1)
    Y = 1 / u - 2 + 3 * u
    V = (5 * g + 1 / g - 2).sqrt()
    W = (g - 1) / g.sqrt()
    J = (2 / (Y + (Y * Y - 4 * u * u).sqrt())) ** (D(1) / 4)
    I = u.sqrt() * J
    hp, hm = ((V + W) / 2).sqrt(), ((V - W) / 2).sqrt()
    return [I, J, (hp - 1) / (hp + 1), (hm - 1) / (hm + 1)], g


def products(q):
    I = q ** (D(3) / 4) * qpoch_real(1, 10, q) * qpoch_real(9, 10, q) / (qpoch_real(4, 10, q) * qpoch_real(6, 10, q))
    J = q ** (D(1) / 4) * qpoch_real(2, 10, q) * qpoch_real(8, 10, q) / (qpoch_real(3, 10, q) * qpoch_real(7, 10, q))
    T = []
    for r in (1, 2):
        A = qpoch_real(2 * r, 10, q) * qpoch_real(10 - 2 * r, 10, q) / (qpoch_real(r, 5, q) * qpoch_real(5 - r, 5, q)) ** 2
        T.append((A - 1) / (A + 1))
    return [I, J, T[0], T[1]]


print("D. Thirty-six values from Table 3 via Proposition 2.1")
lines = ["# m  I(q_m)  J(q_m)  T1(q_m)  T2(q_m)   (q_m = exp(-2 pi sqrt(m/10)), 60 digits)"]
for m in sorted(C):
    q = (-2 * pi() * s(D(m) / 10)).exp()
    Cq = qpoch_real(1, 1, q) ** 6 / (qpoch_real(5, 5, q) ** 6 * q)
    check(abs(Cq / C[m] - 1) < D(10) ** -120, f"m={m}: Table 3 value equals the eta quotient C(tau_m)")
    vals, g = prop21(C[m])
    prods = products(q)
    err = max(abs(a - b) / a for a, b in zip(vals, prods))
    pos = all(v > 0 for v in vals)
    check(err < D(10) ** -120 and pos, f"m={m}: I, J, T1, T2 positive and equal to the products (rel. err {float(err):.0e})")
    lines.append(f"{m} " + " ".join(f"{v:.60e}" for v in vals))
with open(os.path.join(DATA, "values.txt"), "w") as fh:
    fh.write("\n".join(lines) + "\n")

finish("check_D_values")
