"""Rational enclosures by local polynomial integration; no quadrature library."""

from fractions import Fraction as Q
from math import factorial


def bound(c=Q(5, 8)):
    # On z=j+t, 0<=t<=1, approximate exp(-j), exp(-t), 1/(1+c*z).
    # e^-1 is between the degree 29 and 30 sums.
    poly = [Q((-1) ** k, factorial(k)) for k in range(31)]
    hi = sum(poly)
    lo = hi - poly[-1]
    total = Q(0)
    err = Q(0)
    for j in range(32):
        a = 1 + c * j
        ratio = c / a
        # Average product of polynomials times (j+t)/2.
        v = sum(
            (-ratio) ** k
            / a
            * sum(
                p * (Q(j, k + i + 1) + Q(1, k + i + 2)) / 2 for i, p in enumerate(poly)
            )
            for k in range(64)
        )
        total += v * hi**j
        # Exact reciprocal <=1. Exp(-t) truncation <= 1/31!.
        # Upper polynomial for exp(-t) <=2.
        err += Q(j + 1, 2) * (
            hi**j - lo**j + hi**j * (Q(1, factorial(31)) + 2 * ratio**64 / a)
        )
    return total - err, total + err + hi**32 / (2 * c)


def verify(interval, lower, r):
    if not lower < interval[0] <= interval[1] < r:
        raise ValueError("claimed bracket failed")


if __name__ == "__main__":
    a = bound()
    lower = Q(252815391616, 10**12)
    r = lower + Q(1, 10**12)
    verify(a, lower, r)
    print("rational bounds", float(lower), float(r), "internal width", float(a[1] - a[0]))
    for case in [bound(Q(3, 4)), bound(Q(1, 2)), (a[1], a[0])]:
        try:
            verify(case, lower, r)
        except ValueError:
            continue
        raise RuntimeError("bad bracket accepted")
    print("PASS two altered denominators and reversed endpoints rejected")
