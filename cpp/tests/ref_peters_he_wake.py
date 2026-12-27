# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
#
# ref_peters_he_wake.py - coefficients of the finite-state wake of Peters and He, evaluated from the published formulas
# (Peters, Boyd and He, Journal of the American Helicopter Society 34 (4), 1989) in decimal arithmetic of 60 digits.
#
# For the harmonics 0 to N = 12 the cosine states are (m, n) with m = 0..N and n = m + 1, m + 3, ... <= N + 1, and every
# cosine state with m > 0 has a sine state. With H(m, n) = (n + m - 1)!! (n - m - 1)!! / ((n + m)!! (n - m)!!):
#   M(m, n) = (4 / pi) H(m, n);
#   phi(m, n; x) = ((2n + 1) H(m, n))^(1/2) sum over q = m, m + 2, .., n - 1 of
#                  x^q (-1)^((q - m)/2) (n + q)!! / ((q - m)!! (q + m)!! (n - q - 1)!!);
#   Gamma(r, j; m, n) = (-1)^((n + j - 2r)/2) 2 ((2n + 1)(2j + 1))^(1/2) /
#                       ((H(m, n) H(r, j))^(1/2) (j + n) (j + n + 2) ((j - n)^2 - 1))        for r + m even,
#                     = pi sign(r - m) / (2 (H(m, n) H(r, j) (2n + 1)(2j + 1))^(1/2))         for r + m odd, j = n +- 1,
#                     = 0                                                                     otherwise;
#   Lcos = X^m Gamma for r = 0, (X^|m - r| + (-1)^min(r, m) X^(m + r)) Gamma for r > 0,
#   Lsin = (X^|m - r| - (-1)^min(r, m) X^(m + r)) Gamma,       X = tan(chi / 2) at the skew angle chi.
#
# Output (tests/ref_peters_he_wake.txt), one record per line:
#   state m n M                      the cosine states in their order
#   phi x value magnitude ...        for each radius x: value of every cosine state, sum of the magnitudes of its terms
#   gamma power sum ...              for each row of Gamma: sum over the columns k = 1, 2, .. with the weights k^power
#   cos X power sum ..., sin X power sum ...   the same sums of Lcos and Lsin
#
#   python ref_peters_he_wake.py [output file]
import os
import sys
from decimal import Decimal as D
from decimal import getcontext

getcontext().prec = 60
PI = D("3.14159265358979323846264338327950288419716939937510582097494459230781640628620899862803")
N = 12


def dfact(n):
    out = 1
    while n > 1:
        out *= n
        n -= 2
    return out


def H(m, n):
    return D(dfact(n + m - 1) * dfact(n - m - 1)) / D(dfact(n + m) * dfact(n - m))


def power(x, k):
    return D(1) if k == 0 else x ** k


def phi(m, n, x):
    terms = [power(x, q) * (-1) ** ((q - m) // 2) * dfact(n + q) /
             D(dfact(q - m) * dfact(q + m) * dfact(n - q - 1)) for q in range(m, n, 2)]
    f = ((2 * n + 1) * H(m, n)).sqrt()
    return f * sum(terms), f * sum(abs(t) for t in terms)


def gamma(r, j, m, n):
    h, s = (H(m, n) * H(r, j)).sqrt(), D((2 * n + 1) * (2 * j + 1)).sqrt()
    if (r + m) % 2 == 0:
        return (-1) ** (abs(n + j - 2 * r) // 2) * 2 * s / (h * (j + n) * (j + n + 2) * ((j - n) ** 2 - 1))
    return PI * (1 if r > m else -1) / (2 * h * s) if abs(j - n) == 1 else D(0)


def main():
    path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                                              "ref_peters_he_wake.txt")
    cos = [(m, n) for m in range(N + 1) for n in range(m + 1, N + 2, 2)]
    sin = [q for q in cos if q[0] > 0]
    text = ["# ref_peters_he_wake.py: coefficients of the Peters-He wake for the harmonics 0 to %d" % N]

    def line(head, values):
        text.append(head + " " + " ".join("%.17g" % float(v) for v in values))
    for m, n in cos:
        line("state %d %d" % (m, n), [4 / PI * H(m, n)])
    for x in (D(0), D("0.125"), D("0.5"), D("0.75"), D(1)):
        line("phi %s" % x, [v for m, n in cos for v in phi(m, n, x)])
    G = {(a, b): gamma(*a, *b) for a in cos for b in cos}

    def sums(states, f, p):
        return [sum(f(a, b) * (k + 1) ** p for k, b in enumerate(states)) for a in states]

    def lcos(a, b, X):
        r, m = a[0], b[0]
        f = power(X, m) if r == 0 else power(X, abs(m - r)) + (-1) ** min(r, m) * power(X, m + r)
        return f * G[a, b]

    def lsin(a, b, X):
        r, m = a[0], b[0]
        return (power(X, abs(m - r)) - (-1) ** min(r, m) * power(X, m + r)) * G[a, b]

    for p in (0, 1):
        line("gamma %d" % p, sums(cos, lambda a, b: G[a, b], p))
    for X in (D(0), D("0.15"), D("0.5"), D("0.85")):
        for p in (0, 1):
            line("cos %s %d" % (X, p), sums(cos, lambda a, b: lcos(a, b, X), p))
            line("sin %s %d" % (X, p), sums(sin, lambda a, b: lsin(a, b, X), p))
    with open(path, "w", newline="\n") as f:
        f.write("\n".join(text) + "\n")
    print("wrote", path)


if __name__ == "__main__":
    main()
