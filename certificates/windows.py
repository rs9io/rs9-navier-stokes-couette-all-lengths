from math import isqrt
from operator import mul

from flint import fmpq_mat as Mat
from flint import fmpz_mat as IntMat
from model import (
    H,
    J,
    N,
    Q,
    R,
    a,
    b,
    basis,
    bins,
    c,
    check,
    d,
    e,
    folder,
    hmax,
    integral,
    kappa,
    m,
    nodes,
    profile,
)

g = N + 1
size = g * len(nodes)
wall = list(range(N)) + [-1]
signs = [(-1 if j % 2 else 1) for j in wall]
scale = 40 * 10**12
precision = 10**36


def positive(entries):
    n = len(entries)
    check(
        all(len(row) == n for row in entries) and entries == list(map(list, zip(*entries))),
        "matrix symmetry",
    )
    B = [row[: i + 1] for i, row in enumerate(entries)]
    bound = 1 + isqrt(max(0, max(B[i][i] for i in range(n))))
    for i in range(n):
        B[i][i] -= n * (bound + 1)
    for i in range(0, n, 16):
        rows = B[i:]
        L = [[] for row in rows]
        width = min(16, len(rows))
        for j in range(width):
            u = L[j]
            v = rows[j][i + j] - sum(map(mul, u, u))
            check(v > 0, ("pivot", i + j))
            q = isqrt(v)
            check(q < bound, "column size")
            u.append(q)
            for k in range(j + 1, len(rows)):
                z = L[k]
                z.append((rows[k][i + j] - sum(map(mul, u, z))) // q)
        if width < len(rows):
            U = IntMat(L[width:])
            for k, row in enumerate((U * U.transpose()).tolist()):
                for j in range(k + 1):
                    rows[width + k][i + width + j] -= int(row[j])


def scaled(A):
    numer, denom = A.numer_denom()
    check(denom > 0, "matrix denominator")
    return [[int(x * precision // denom) for x in row] for row in numer.tolist()]


def gram_tables():
    V, D, S = zip(*(basis(i) for i in wall))
    V = [*V[:-1], 0 * V[-1]]

    def part(t, U, W, h):
        phases = (0, -1, 0, 1)
        return Mat(
            [
                [phases[(j % 2 - i % 2 - t % 2) % 4] * integral(h * r * s) for j, s in zip(wall, W)]
                for i, r in zip(wall, U)
            ]
        )

    return [
        [
            part(t, D, D, D[t]),
            part(t, V, V, D[t]),
            part(t, D, V, S[t]),
            part(t, D, V, V[t]),
            part(t, V, D, S[t]),
            part(t, V, D, V[t]),
        ]
        for t in range(6)
    ]


def stresses(tables, f, wave):
    result = {}
    for x in nodes:
        for z in nodes:
            t = z - x
            q = c * (wave + t)
            coeff = profile(f, t)
            P, Q0, U, V, X, Y = [
                sum((h * M for h, M in zip(coeff, col)), Mat(g, g)) for col in zip(*tables)
            ]
            result[x, z] = (q * P, q * Q0, (U + q * q * V) / 2, (X + q * q * Y) / 2)
    return result


def stress_matrix(table, j, wave):
    rows = []
    for x in nodes:
        left = c * (j - wave + x)
        out = [[] for t in wall]
        for z in nodes:
            right = c * (j + z)
            P, S, U, X = table[x, z]
            for row, block in zip(out, (P - left * right * S + right * U - left * X).tolist()):
                row.extend(block)
        rows.extend(out)
    return Mat(rows)


def observation(reflected):
    V, D, _ = zip(*(basis(i) for i in wall[:-1]))
    values = []
    for x in nodes[::-1] if reflected else nodes:
        coeff = profile(a, x)
        k = c * (1 + x)
        row = [
            sum(
                h * integral(D[t] * D[j] + k * k * V[t] * V[j])
                for t, h in enumerate(coeff)
                if (t - j) % 2 == 0
            )
            for j in wall[:-1]
        ] + [0]
        if reflected:
            row = [u * v for u, v in zip(row, signs)]
        values.extend(row)
    T = Mat([values])
    return T.transpose() * T / (2 * R)


def costs_input():
    length = size * (size + 1) // 2
    with (folder / "costs.csv").open() as source:
        for i in range(100):
            row = list(map(int, source.readline().split(",")))
            check(len(row) == length, ("triangle", i))
            entries = [[0] * size for j in range(size)]
            pos = 0
            for j in range(size):
                for k in range(j + 1):
                    entries[k][j] = entries[j][k] = row[pos]
                    pos += 1
            yield entries
        check(not source.read(), "trailing data")


def lift(entries):
    return [[x * (precision // scale) for x in row] for row in entries]


def endpoint(V, D):
    return [[x + y for x, y in zip(row, col)] for row, col in zip(lift(V), scaled(hmax * D))]


def check_pair(A, B, L, Q0):
    zero = [0] * size
    rows = [x + y + z for x, y, z in zip(L, A, B)]
    rows.extend(list(x) + y + zero for x, y in zip(zip(*A), Q0))
    rows.extend(list(x) + zero + y for x, y in zip(zip(*B), Q0))
    positive(rows)


interpolation = Mat([[t**i for i in range(6)] for t in nodes]).inv()


def map_to_powers():
    return Mat(
        [
            [
                sum(
                    interpolation[i, l] * interpolation[k - i, r]
                    for i in range(6)
                    if 0 <= k - i < 6
                )
                for l in range(6)
                for r in range(6)
            ]
            for k in range(11)
        ]
    ).numer_denom()


power, denominator = map_to_powers()


def pull(entries):
    blocks = [
        [x for row in entries[i : i + g] for x in row[j : j + g]]
        for i in range(0, size, g)
        for j in range(0, size, g)
    ]
    return power * IntMat(blocks)


def verify_envelopes():
    check(scale == 40 * 10**12 and precision % scale == 0, "matrix scales")
    check((hmax, kappa) == (Q(9, 8), Q(21, 40)), "cost multipliers")
    tables = gram_tables()
    low = stresses(tables, m, 0)
    A, B = stresses(tables, a, 1), stresses(tables, b, 1)
    costs = {}
    data = costs_input()
    for j in range(1 - J, J + 1):
        D = stress_matrix(low, j, 0)
        check(D == D.transpose(), ("low symmetry", j))
        if abs(j) == 1:
            D -= observation(j < 0)
        if j == J:
            D *= 2
        X = stress_matrix(A, j, 1) * kappa * e / 2
        Y = stress_matrix(B, j, 1) * kappa * d / 2
        if j <= 0:
            X, Y = X.transpose(), Y.transpose()
        X, Y = scaled(X), scaled(Y)
        for i in range(bins):
            V = next(data)
            costs[j, i, R] = pull(V)
            U = next(data)
            costs[j - 1, i, Q(1)] = pull(U)
            left = lift(U)
            for block in (lift(V), endpoint(V, D)):
                check_pair(X, Y, *((left, block) if j > 0 else (block, left)))
    check(next(data, None) is None, "matrix count")
    return costs


def overlap(k, j, i, width):
    left = c * (j + Q(i, bins) - Q(1, 2))
    return max(Q(0), min(left + c / bins, k + width * c / 2) - max(left, k - width * c / 2))


def cost_at(k, costs):
    total = Mat(g, g)
    for sign in (1, -1):
        sums = Mat(1, g * g)
        for (j, i, width), entries in costs.items():
            length = overlap(sign * k, j, i, width)
            if length:
                t = sign * k / c - j
                u, r = Mat([[length * t**p for p in range(11)]]).numer_denom()
                sums += Mat(u * entries) / r
        A = Mat(g, g, sums.entries())
        if sign < 0:
            A = Mat([[u * x * y for u, y in zip(row, signs)] for row, x in zip(A.tolist(), signs)])
        total += A
    check(total == total.transpose(), "pullback symmetry")
    return total / (2 * H * scale * denominator)
