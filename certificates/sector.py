from itertools import combinations

from flint import fmpz_mpoly_ctx
from model import Q, alpha, beta, check, gamma, kappa, p, r, s, v, w

C = fmpz_mpoly_ctx.get(("x", "y", "z", "w"))
X, Y, Z, W = C.gens()


def positive(p, vertices=None, depth=0):
    if vertices is None:
        vertices = [[int(i == j) for i in range(4)] for j in range(4)]
    bad = [d for d, c in p.to_dict().items() if c < 0]
    if not bad:
        return 1
    v = min(bad, key=lambda d: sum(c > 0 for c in d))
    support = [i for i, t in enumerate(v) if t]
    if depth > 64 or len(support) < 2:
        raise ArithmeticError(("sector", v, depth))

    def dist(pair):
        a, b = pair
        return sum((x - y) ** 2 for x, y in zip(vertices[a], vertices[b]))

    i, j = max(combinations(range(4) if p.total_degree() == 8 else support, 2), key=dist)
    total = 0
    for a, b in [(i, j), (j, i)]:
        u = [2 * t if r != a else t for r, t in enumerate(C.gens())]
        u[b] += u[a]
        new = [[2 * s for s in r] for r in vertices]
        new[a] = [x + y for x, y in zip(vertices[a], vertices[b])]
        total += positive(p.compose(*u), new, depth + 1)
    return total


def sectors():
    check(
        kappa == Q(21, 40)
        and [p, r, s, v, w, alpha, beta, gamma]
        == [Q(x, 1000) for x in (400, 180, 70, 200, 500, 955, 355, 85)],
        "sector parameters",
    )
    D = X * X + Y * Y + Z * Z + W * W
    t = X * X + Y * Y
    b = X * X - Y * Y
    T = 2 * Z * W - b
    S = t * (D * D + T * T) + 2 * b * T * D
    leaves = [positive(21**2 * D**4 - 40**2 * W * W * S)]
    for z in [Z, -Z]:
        R = 2 * (z * W - X * Y)
        A = W * (Y * D + X * R)
        B = W * (X * D + Y * R)
        H = D * (D - W * W) + W * z * R
        d = D**2
        P = (
            1000 * (W * X * B + X * X * H) * d
            - 16 * (5 * A * W - Y * d) ** 2
            - 45 * (2 * B * W - X * d) ** 2
            - 70 * (H * W) ** 2
        )
        P += (-955 * X * X + 355 * Y * Y + 85 * z * z) * d**2
        leaves.append(positive(P))
    return leaves
