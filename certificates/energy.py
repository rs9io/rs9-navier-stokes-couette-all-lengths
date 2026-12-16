from math import comb, factorial

from flint import fmpq as Q
from model import check


def interval(z, re, derivative=False):
    check(1 <= z <= 36 and 177 <= re <= 202, "determinant arguments")
    a, b = [Q(1)], [Q(0)]
    for i in range(1, 65):
        t = 4 * a[-1] - (re**2 * a[-3] if i >= 3 else 0)
        u = 4 * b[-1] - (re**2 * b[-3] if i >= 3 else 0)
        a.append(z * t)
        b.append(t + z * u)
    center = 2 * sum(x / factorial(2 * i + 4) for i, x in enumerate(b if derivative else a))
    radius = Q(4 * 65 * 200**65, factorial(134))
    return center - radius, center + radius


def energy_edges():
    for n in (1, 2):
        check(
            sum(
                Q(2 * comb(n, j) * 4 ** (n - j) * (-(177**2)) ** j, factorial(4 + 2 * n + 4 * j))
                for j in range(n + 1)
            )
            < 0,
            "energy coefficients",
        )
    low = Q(17721418680183, 10**11)
    left = Q(1433936061, 10**8)
    right = left + Q(2, 10**8)
    slope = interval(left, low, True)[0] / left**2
    check(interval(left, low, True)[1] < 0 < interval(right, low, True)[0], "critical frequency")
    check(interval(left, low)[0] + slope * right**2 * (right - left) > 0, "threshold lower")
    check(interval(left, low + Q(1, 10**11))[1] < 0, "threshold upper")
    minus, plus = 244791747276, 558075241883
    for j, direction in [(minus, -1), (plus, 1)]:
        for n, sign in [(j, -direction), (j + 1, direction)]:
            check(min(sign * x for x in interval(Q(n, 10**11) ** 2, Q(202))) > 0, "edge bracket")
    check(plus > 2 * (minus + 1), "octave")
    return [17721418680183, minus, plus]
