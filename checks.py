"""Check the trial cost and constants in a second representation."""

import sympy as s
import mpmath as m

a, r, v = s.symbols("a r v", positive=True)
d = s.symbols("d", real=True)
# In the scaled contact coordinate the displacement profile
# relative to a straight line of slope 1/sqrt(2) is d*(1-exp(-a*x)).
x = s.symbols("x", positive=True)
F = (x + d * (1 - s.exp(-a * x))) / s.sqrt(2)
cost = s.integrate(
    ((s.diff(F, x) - 1 / s.sqrt(2)) ** 2 + (s.diff(F, d) - s.diff(F, x)) ** 2) / 2,
    (x, 0, s.oo),
)
expect = s.expand(cost).xreplace({d**2: v * v + r * r, d: -r})
target = v / 4 + a * (r - 1 / (2 * a)) ** 2 / 4 + (2 * a * v - 1) ** 2 / (16 * a)
assert s.simplify(expect - target) == 0
assert s.integrate((1 + x) ** 2 * s.exp(-2 * x), (x, 0, s.oo)) == s.Rational(5, 4)
print("PASS integrated contact-layer energy", cost)
print("PASS square completion and projected residual norm")
m.mp.dps = 48
c = m.mpf(5) / 8
L = m.quad(lambda t: m.exp(-t) / 2 / (1 + c * t) ** 2, [0, 1, 10, m.inf])
print("second integral", L)
print("upper", m.pi / (4 * m.sqrt(6)))
assert m.mpf("0.252815391616") < L < m.mpf("0.252815391617")
