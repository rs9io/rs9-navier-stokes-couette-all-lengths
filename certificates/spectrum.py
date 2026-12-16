import itertools
from functools import cache
from math import comb

from flint import fmpq_mat as Mat
from model import (
    H,
    J,
    N,
    Q,
    R,
    a,
    alpha,
    b,
    basis,
    beta,
    bins,
    c,
    check,
    d,
    e,
    epsilon,
    gamma,
    integral,
    m,
    mu,
    nu0,
    nu1,
    p,
    profile,
    r,
    rho,
    s,
    tail_cost,
    tau,
    v,
    w,
    y,
)
from windows import cost_at, positive, scaled

size = N + 4
V, G, S = zip(*(basis(i) for i in range(size)))


def product(left, right, weight=1, imaginary=False):
    return Mat(
        [
            [
                (j % 2 - i % 2 if imaginary else int((i + j) % 2 == 0)) * integral(u * h * weight)
                for j, h in enumerate(right)
            ]
            for i, u in enumerate(left)
        ]
    )


K = product(G, G)
M = product(V, V)
D0 = product(S, S)
T = product(V, G, imaginary=True)
YG = product(G, G, y, True)
YV = product(V, V, y, True)
check(T == T.transpose(), "shear form")
check(
    D0 == Mat([[Q(int(i == j), 2 * i + 5) for j in range(size)] for i in range(size)]), "wall norm"
)


def row(coeff):
    return Mat([coeff + [0] * (size - len(coeff))])


def forms(k):
    B = K + k * k * M
    D = D0 + k * k * (K + B)
    skew = k * (YG + k * k * YV)
    return B, D, skew


def gram(u):
    return u.transpose() * u


def cross(u, z):
    P = u.transpose() * z
    return (P + P.transpose()) / 2


def schur(A):
    u = A.tolist()
    check(all(not x for line in u[N:] for x in line[: N - 4]), "cross support")
    P = Mat([line[:N] for line in u[:N]])
    X = Mat([line[N:] for line in u[:N]])
    F = Mat([[int(i == j) * (2 * j + 5) / rho for j in range(N, size)] for i in range(N, size)])
    return P - X * F * X.transpose()


def filters(k):
    return max(Q(0), min(Q(1), ((c + H) / 2 - abs(k - c)) / H)), max(Q(0), 1 - k / H)


def linear(k, B, F):
    h, t = filters(k)
    u = h * row(profile(a, k / c - 1))
    z = h * row(profile(b, k / c - 1))
    low = t * row(profile(m, k / c))
    x, y0, j = u * B, z * B, low * B
    compare = tau * (
        (e / d * (x * u.transpose())[0, 0] + d / e * (y0 * z.transpose())[0, 0]) / 2
        + (j * low.transpose())[0, 0] / (d * e)
    )
    la, delta, lm = u * F, z * F - x, low * F
    for part in [x, y0, j, la, delta, lm]:
        check(not any(part.entries()[N:]), "linear support")
    wave = (
        alpha * gram(x) - beta * (d / e) ** 2 * gram(y0) + v * cross(y0, la) + w * cross(x, delta)
    )
    wave -= ((e / d) ** 2 / p * gram(la) + gram(delta) / r) / 4
    return compare, tau * (wave / 2 - gamma * gram(j) / e**2 - gram(lm) / (4 * s * d * d))


def drift(k, charge, costs, at_zero=False):
    B, D, skew = forms(k)
    cost = tau * cost_at(k, costs)
    mid = Mat([[B[i, j] if min(i, j) >= N - 12 else 0 for j in range(N)] for i in range(N)])
    out = []
    for nu in (nu0, nu1):
        compare, Y = linear(k, B, skew + k * T - nu * D)
        W = schur((nu - epsilon) * D - k * T - charge * B + Y) - mu * tail_cost * mid
        if at_zero:
            check(not k, "extra flux frequency")
            W = Mat([line + [0] for line in W.tolist()] + [[0] * N + [(nu - epsilon) / 3]])
            out.append(W - cost)
        else:
            out.append(W - Mat([line[:N] for line in cost.tolist()[:N]]))
    return [*out, Mat([[Q(4, 5) - compare]])]


@cache
def extrapolate(degree):
    return Mat(
        [
            [
                Q(comb(degree, j) * i**j * (degree - i) ** (degree - j), degree**degree)
                for j in range(degree + 1)
            ]
            for i in range(degree + 1)
        ]
    ).inv()


def coefficients(function, lo, hi, degree):
    samples = [function(lo + (hi - lo) * i / degree) for i in range(degree + 1)]
    test = function(lo + (hi - lo) * Q(7, 17))
    for index, group in enumerate(zip(*samples)):
        n = group[0].nrows()
        vals = Mat([A.entries() for A in group])
        controls = [Mat(n, n, z) for z in (extrapolate(degree) * vals).tolist()]
        check(
            sum(
                (comb(degree, i) * 7**i * 10 ** (degree - i) * U for i, U in enumerate(controls)),
                Mat(n, n),
            )
            == 17**degree * test[index],
            ("polynomial", lo, index),
        )
        yield controls


def definite(A):
    check(A == A.transpose(), "spectrum symmetry")
    try:
        positive(scaled(A))
    except ArithmeticError:
        return False
    return True


def prove(seq, lo, hi, depth=0):
    if all(map(definite, seq)):
        return 1
    check(depth < 30 and definite(seq[0]) and definite(seq[-1]), ("spectrum", lo, hi))
    left, right = [seq[0]], [seq[-1]]
    while len(seq) > 1:
        seq = [(x + y) / 2 for x, y in itertools.pairwise(seq)]
        left.append(seq[0])
        right.append(seq[-1])
    h = (lo + hi) / 2
    return prove(left, lo, h, depth + 1) + prove(right[::-1], h, hi, depth + 1)


def cover(costs):
    check((J, N, bins, R, c) == (5, 18, 5, Q(3, 5), Q(15, 4)), "partition")
    check(all(definite(A) for A in drift(Q(0), Q(0), costs, True)), "zero frequency")
    counts = [0, 0, 0]
    for i in range((J + 1) * bins):
        lo, hi = c * i / bins, c * (i + 1) / bins
        charge = tail_cost if lo >= (J - 1) * c else Q(0)

        def matrices(k, charge=charge):
            return drift(k, charge, costs)

        for j, seq in enumerate(coefficients(matrices, lo, hi, 14)):
            counts[j] += prove(seq, lo, hi)
    return counts
