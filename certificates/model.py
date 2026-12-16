import json
from functools import cache
from math import comb, isqrt
from pathlib import Path

from flint import fmpq as Q
from flint import fmpq_poly as Poly

folder = Path(__file__).resolve().parent
N, J, bins = 18, 5, 5
c, R = Q(15, 4), Q(3, 5)
H = R * c
nu0, nu1 = Q(1, 202), Q(1, 177)
epsilon, rho, mu = Q(1, 100000), Q(7, 2000), Q(7, 20)
tail_cost, kappa, hmax = Q(3, 5), Q(21, 40), Q(9, 8)
p, r, s, v, w, alpha, beta, gamma = [Q(n, 1000) for n in (400, 180, 70, 200, 500, 955, 355, 85)]
nodes = tuple(Q(i, 20) for i in (-20, -13, -4, 4, 13, 20))
y = Poly([0, 1])


def check(condition, tag):
    if not condition:
        raise ArithmeticError(tag)


def read_profiles():
    rows = json.loads((folder / "profiles.json").read_text())
    check([len(row) for row in rows] == [3] + [6] * 9, "profile sizes")
    check(all(type(t) is int for row in rows for t in row), "integer data")
    values = [[Q(t, 10**6) for t in row] for row in rows]
    check(min(values[0]) > 0, "positive scales")
    check(
        all(not z for j, row in enumerate(values[7:]) for i, z in enumerate(row) if (i + j) % 2),
        "low parity",
    )
    return *values[0], values[1:4], values[4:7], values[7:]


d, e, tau, a, b, m = read_profiles()


def profile(f, t):
    return [u + t * (v + t * w) for u, v, w in zip(*f)]


@cache
def legendre(n):
    if n < 2:
        return Poly([1]) if n == 0 else y
    return ((2 * n - 1) * y * legendre(n - 1) - (n - 1) * legendre(n - 2)) / n


def primitive(u):
    t = u.integral()
    return t - t(Q(-1, 2))


def integral(u):
    return primitive(u)(Q(1, 2))


def basis(i):
    h = legendre(i + 2)(2 * y)
    g = primitive(h)
    return primitive(g), g, h


def avg(u):
    return sum((u[i] / (i + 1) for i in range(0, len(u), 2)), Q(0))


def upper_root(x):
    check(x >= 0, "root")
    n = 10**10
    return Q(isqrt(int(x.p) * n * n // int(x.q)) + 1, n)


def bern_max(f, lo, hi):
    q = f(Poly([lo, hi - lo]))
    n = max(0, q.degree())
    return max(sum(q[i] * Q(comb(j, i), comb(n, i)) for i in range(j + 1)) for j in range(n + 1))


@cache
def coupling(width, j):
    U = [
        sum(
            (
                comb(n, h) * (R / 2) ** h * avg(legendre(j) * y**h) * (-width * y / 2) ** (n - h)
                for h in range(n + 1)
            ),
            Poly(),
        )
        for n in range(5)
    ]
    return [
        (i, k, (2 * j + 1) * avg(U[i] * U[k])) for i in range(5) for k in range(5) if U[i] and U[k]
    ]


def terms(f, wave):
    norms = [Poly() for j in range(5)]
    for parity in range(2):
        F = [sum(row[i] * basis(i)[0] for i in range(parity, 6, 2)) for row in f] + [Poly(), Poly()]
        G = [t.derivative() for t in F]
        u = [c * (wave * G[i] + G[i - 1]) for i in range(5)]
        z = [
            (G[i].derivative() + c**2 * (wave * F[i] + 2 * wave * F[i - 1] + F[i - 2])) / 2
            for i in range(5)
        ]
        for j in range(5):
            for i, k, g in coupling(Q(1) if wave else R, j):
                norms[j] += g * (u[i] * u[k] + z[i] * z[k])
    return norms


def tails():
    A, B, M = terms(a, 1), terms(b, 1), terms(m, 0)
    wave = [(tau * kappa) ** 2 * (e**2 * x + d**2 * z) / R for x, z in zip(A, B)]
    low = [(tau * hmax) ** 2 * x for x in M]
    check(all(not f[j] for f in wave + low for j in range(1, len(f), 2)), "wall parity")
    cap = max(
        sum(upper_root(bern_max(f, Q(i, 32), Q(i + 1, 32))) for f in wave + low) for i in range(16)
    )
    check(cap < tail_cost, "stress bound")
    eta = nu0 - epsilon
    r1 = Q(1, (2 * N + 3) * (2 * N + 7))
    r2 = Q(1, (2 * N + 1) * (2 * N + 5))
    high = tail_cost * (1 + 1 / mu)
    check(eta > high * r2 and eta - r1 * (high + r2 / (4 * eta)) > rho > 0, "wall tail")
    check(eta * ((J - 1) * c) ** 2 > tail_cost + Q(1, 2), "frequency tail")
    return str(cap)
