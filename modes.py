"""Interval certificate for spatial equal-mass inertia estimates. No external inputs."""

from itertools import combinations, combinations_with_replacement
from flint import arb as R, acb as C, arb_mat as RM, acb_mat as CM, ctx


def eye(n):
    return CM([[int(i == j) for j in range(n)] for i in range(n)])


def kite(t, z):
    return [[(t - 2) / 4, R(0)], [(t + 2) / 4, R(0)], [-t / 4, z / 2], [-t / 4, -z / 2]]


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def lap(q):
    G = RM(4, 4)
    D = RM(8, 8)
    for i, j in combinations(range(4), 2):
        vec = [q[i][k] - q[j][k] for k in range(2)]
        r2 = dot(vec, vec)
        w = 1 / (r2 * r2.sqrt())
        for a, sa in [(i, 1), (j, -1)]:
            for b, sb in [(i, 1), (j, -1)]:
                G[a, b] += sa * sb * w
                for k, idx in ((0, 0), (0, 1), (1, 0), (1, 1)):
                    D[2 * a + k, 2 * b + idx] += (
                        sa * sb * w * (3 * vec[k] * vec[idx] / r2 - int(k == idx))
                    )
    return G, D


def kite_res(t, z):
    q = kite(t, z)
    G, D = lap(q)
    F = G * RM(q)
    omega = F[2, 1] / q[2][1]
    A = RM([[F[i, 0] - omega * q[i][0]] for i in range(2)])
    J = RM(2, 2)
    for j, der in enumerate(([1, 0, 1, 0, -1, 0, -1, 0], [0, 0, 0, 0, 0, 2, 0, -2])):
        v = RM([[R(e) / 4] for e in der])
        w = -D * v - v * omega
        for i in range(2):
            J[i, j] = w[2 * i, 0] - q[i][0] * w[5, 0] / q[2][1]
    return A, J


def centers():
    # A posteriori contraction and a separate sign bracket.
    t, z = R("2.114749"), R("1.714")
    for _ in range(6):
        f, J = kite_res(t, z)
        change = J.solve(f)
        t, z = (t - change[0, 0]).mid(), (z - change[1, 0]).mid()
    rad = R(2) ** (-160)
    f, J = kite_res(t, z)
    inv = J.inv().mid()
    assert not inv.det().contains(0)
    td, zd = R(t, rad), R(z, rad)
    err = RM([[1, 0], [0, 1]]) - inv * kite_res(td, zd)[1]
    delta = inv * f
    for i in (0, 1):
        assert abs(delta[i, 0]) < rad / 4 and abs(err[i, 0]) + abs(err[i, 1]) < R(1) / 4
    assert td > 2 and td < R("2.12") and zd > R("1.71") and zd < R("1.72")

    def poly(s):
        return s**7 + 6 * s**5 - s**4 + 25 * s**3 + 2 * s**2 - 1

    s = R(".316")
    for _ in range(6):
        s = (s - poly(s) / (7 * s**6 + 30 * s**4 - 4 * s**3 + 75 * s**2 + 4 * s)).mid()
    assert poly(s - rad) < 0 < poly(s + rad)
    v = R(s, rad)
    assert v > R(".31") and v < R(".32")
    print("bracket centers", *[a.str(18) for a in (td, zd, v)])
    return {
        "square": kite(R(0), R(1)),
        "kite": kite(td, zd),
        "line": [[x, R(0)] for x in (-R(1), -v, v, R(1))],
        "triangle": [
            [R(1), R(0)],
            [-R(1) / 2, R(3).sqrt() / 2],
            [-R(1) / 2, -R(3).sqrt() / 2],
            [R(0), R(0)],
        ],
    }


def cubic(q, g, H, J, s, v):
    # b = D^3(g U)[v,v,.], using complex bilinear contractions
    b = CM(8, 1)
    for i, j in combinations(range(4), 2):
        d = [q[i][k] - q[j][k] for k in range(2)]
        u = [v[2 * i + k, 0] - v[2 * j + k, 0] for k in range(2)]
        rr = dot(d, d)
        for k in range(2):
            f = (
                3
                * (
                    2 * u[k] * dot(d, u)
                    + d[k] * dot(u, u)
                    - 5 * d[k] * dot(d, u) ** 2 / rr
                )
                / rr.sqrt() ** 5
            )
            b[2 * i + k, 0] += g * f
            b[2 * j + k, 0] -= g * f
    M = eye(8) * (4 * s**2) + J * (4 * s) - H
    assert abs(M.det()) > 0
    w = M.solve(b / 2)
    return (v.transpose() * (H * w + b / 6))[0, 0]


def center_spectrum(q, line):
    G, D = lap(q)
    Aq = G * RM(q)
    omega = sum(dot(a, b) for a, b in zip(q, Aq.tolist())) / sum(dot(a, a) for a in q)
    assert omega > 0 and (Aq - RM(q) * omega).contains(RM(4, 2))
    g = 1 / omega
    A = G * g
    if line:
        k = A.trace() - 1
        d = (2 * ((A * A).trace() - 1) - k * k).sqrt()
        vert = [((k - d) / 2).sqrt(), ((k + d) / 2).sqrt()]
    else:
        vert = [(A.trace() - 2).sqrt()]
    J = CM(
        [
            [int(i // 2 == j // 2 and i != j) * (1 if i % 2 else -1) for j in range(8)]
            for i in range(8)
        ]
    )
    H = eye(8) + CM(D) * g
    p = CM([[e] for row in q for e in row])
    P = eye(8)
    for v in (
        p,
        J * p,
        CM([[i % 2] for i in range(8)]),
        CM([[1 - i % 2] for i in range(8)]),
    ):
        P -= v * v.transpose() / (v.transpose() * v)[0, 0]
    for cols in combinations(range(8), 4):
        B = CM([[P[i, j] for j in cols] for i in range(8)])
        M = B.transpose() * B
        if M.det().real > R(".0001"):
            break
    else:
        raise ValueError()
    R0 = M.inv() * B.transpose()
    a, b = R0 * H * B, (R0 * J * B) * (-2)
    F = CM(8, 8)
    for i in range(4):
        F[i, i + 4] = 1
        for j in range(4):
            F[i + 4, j] = a[i, j]
            F[i + 4, j + 4] = b[i, j]
    return g, H, J, vert, B, F


def power(u, alpha):
    # Coefficients by u y'=alpha u' y.
    y = [1 / u[0].sqrt() ** (1 if alpha == -R(1) / 2 else 3)]
    for n in range(1, len(u)):
        y.append(
            sum(((alpha + 1) * k - n) * u[k] * y[n - k] for k in range(1, n + 1))
            / (n * u[0])
        )
    return y


def response(q, g, H, J, n):
    # Planar slots then the four heights. X is a vector series.
    G, _ = lap(q)
    L = CM(12, 12)
    Rj = CM(12, 12)
    for i in range(8):
        for j in range(8):
            L[i, j] = H[i, j]
            Rj[i, j] = J[i, j]
    for i in range(4):
        for j in range(4):
            L[8 + i, 8 + j] = -G[i, j] * g
    X = [
        CM([[a] for row in q for a in row] + [[0]] * 4),
        CM([[0]] * 8 + [[C(x, -y)] for x, y in q]),
    ] + [CM(12, 1) for _ in range(n - 1)]
    assert ((L + eye(12)) * X[1]).contains(CM(12, 1))
    for m in range(2, n + 1):
        b = CM(12, 1)
        energy = sum((X[k].transpose() * X[m - k])[0, 0] for k in range(m + 1)) / 2
        for i, j in combinations(range(4), 2):
            pairs = [(2 * i, 2 * j), (2 * i + 1, 2 * j + 1), (8 + i, 8 + j)]
            d = [[x[a, 0] - x[c, 0] for a, c in pairs] for x in X[: m + 1]]
            u = [sum(dot(d[h], d[k - h]) for h in range(k + 1)) for k in range(m + 1)]
            energy += g * power(u, R(-1) / 2)[m]
            w = power(u, R(-3) / 2)
            for idx, (a, c) in enumerate(pairs):
                force = -g * sum(d[k][idx] * w[m - k] for k in range(m + 1))
                b[a, 0] += force
                b[c, 0] -= force
        if m == n:
            return energy
        M = eye(12) * (-m * m) + Rj * C(0, 2 * m) - L
        assert abs(M.det()) > 0
        X[m] = M.solve(b)


def certify(q, name):
    g, H, J, vert, B, F = center_spectrum(q, name == "line")
    _, V = F.mid().eig(right=True, algorithm="rump")
    V = V.mid()
    assert abs(V.det()) > 0
    A = V.inv() * F * V
    small = R(2) ** (-90)
    roots = []
    for i in range(8):
        assert sum(abs(A[i, j]) for j in range(8) if j != i) < small
        err = R(0, small)
        roots.append(A[i, i] + C(err, err))
    assert all(abs(a - b) > R("0.1") for a, b in combinations(roots, 2))
    imag = []
    for i, s in enumerate(roots):
        if abs(s.real) > R(".01"):
            continue
        # Reflection across imaginary axis (gyroscopic pairs) and isolation imply Re s=0.
        assert s.overlaps(-s.conjugate()) and abs(s.imag) > R(".01")
        assert all(
            abs(s.conjugate() + r) > R(".01") for j, r in enumerate(roots) if j != i
        )
        if s.imag < 0:
            continue
        imag.append(s.imag)
        others = [j for j in range(8) if i != j]
        block = CM([[A[k, j] - int(k == j) * s for j in others] for k in others])
        assert abs(block.det()) > 0
        y = block.solve(CM([[-A[k, i]] for k in others]))
        p = V * CM([[1 if j == i else y[others.index(j), 0]] for j in range(8)])
        v = B * CM([[p[j, 0]] for j in range(4)])
        norm = (v.conjugate().transpose() * v)[0, 0].real.sqrt()
        assert norm > 0
        v = v / norm
        assert ((eye(8) * (s * s) + J * (2 * s) - H) * v).contains(CM(8, 1))
        if name == "triangle":
            full = roots + [C(0, t) for t in (R(0), R(1), -R(1), vert[0], -vert[0])]
            gap = min(abs(3 * s - a - b) for a in full for b in full)
            K = abs(cubic(q, g, H, J, s, v))
            print(
                name,
                "frequency",
                s.imag.str(13),
                "gap",
                gap.str(10),
                "cubic",
                K.str(11),
            )
            assert gap > (R(".09") if s.imag < 1 else R(".59")) and K > R(".16")
        else:
            qcoef = abs((v.transpose() * H * v)[0, 0])
            print(name, "frequency", s.imag.str(13), "quadratic", qcoef.str(10))
            assert qcoef > R(".01")
    print(
        name, "vertical", [x.str(13) for x in vert], "shape imaginary pairs", len(imag)
    )
    assert len(imag) == dict(line=2, square=0, kite=1, triangle=2)[name]
    assert all(x > 1 for x in vert)
    if name != "triangle":
        assert all(x > 1 for x in imag)
    assert all(
        abs(a - b) > R(".01") for a, b in combinations(vert + imag + [R(0), R(1)], 2)
    )
    if name == "triangle":
        assert min(vert) > max(imag)
        pool = [R(0), R(1), -R(1)] + imag + [-x for x in imag]
        for tau in imag:
            gap = min(
                abs(3 * tau - sum(v))
                for v in combinations_with_replacement(pool, 3)
                if any(abs(x - tau) > R(".01") for x in v)
            )
            print("triangle cubic competitor distance", gap.str(12))
            assert gap > (R(".02") if tau < 1 else R(".25"))

    if name != "line":
        n = 6 if name == "triangle" else 4
        full = roots + [C(0, t) for t in (R(0), R(1), -R(1), vert[0], -vert[0])]

        def dist(pool, k, target):
            return min(
                abs(sum(c) - target) for c in combinations_with_replacement(pool, k)
            )

        gap = dist(full, n - 1, C(0, n))
        coeff = response(q, g, H, J, n)
        print(name, "order", n, "gap", gap.str(10), "response", coeff.str(15))
        assert gap > R(dict(square=".35", kite=".12", triangle=".037")[name]) and abs(
            coeff
        ) > R(".1")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    ctx.prec = 300
    for name, q in centers().items():
        certify(q, name)
