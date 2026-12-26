"""Two tight pairs: rational coefficient comparison, then a Fourier diagnostic."""

from fractions import Fraction as Q
import numpy as np
from scipy.optimize import root, brentq


def exact():
    # Pure cos(4*t) term: 35/8 times 1/8, at angle t+pi/4 for all four vectors.
    c = -4 * Q(35, 8) * Q(1, 8) * Q(1, 4)
    M = [[-19, -8], [-8, -16]]
    rhs = [2 * c, -2 * c]
    A = Q(M[1][1] * rhs[0] - M[0][1] * rhs[1], 19 * 16 - 64)
    B = (rhs[1] + 8 * A) / (-16)
    assert -19 * A - 8 * B == rhs[0]
    rcoef = (-5 * c) / (-16)
    ucoef = c - 2 * A
    from_positions = 2 * A + rcoef
    from_virial = -ucoef / 16
    print(
        "cross, inner radial, tangential, potential, inertia",
        c,
        A,
        B,
        ucoef,
        from_positions,
    )
    assert from_positions == from_virial == Q(49, 1024)
    assert rcoef - 2 * A != from_virial


def series(z, f, t):
    m = len(f)
    X = t[:, None] * f

    def apply(k):
        return np.c_[
            (np.cos(X + k * np.pi / 2) * f**k) @ z[:m],
            (np.sin(X + k * np.pi / 2) * f**k) @ z[m:],
        ]

    return tuple(apply(h) for h in range(3))


def rot(t, v):
    c, s = np.cos(t), np.sin(t)
    return np.c_[c * v[:, 0] - s * v[:, 1], s * v[:, 0] + c * v[:, 1]]


def turn(v):
    return np.c_[-v[:, 1], v[:, 0]]


def norm2(v):
    return (v * v).sum(1)[:, None]


def grav(v):
    return -v / norm2(v) ** 1.5


def orbit(rho, n):
    t = np.arange(16 * n) * np.pi / (8 * n)
    h = np.sqrt(rho**3 / 2)

    def calc(z, output=False):
        om, k = z[:2]
        mu = 1 + rho**3 * k
        ell = mu - om * h
        outer = 4 * np.arange(1, n + 1)
        inner = 2 * np.arange(1, 2 * n + 1)
        X, dX, ddX = series(z[2 : 2 + 2 * n], outer, t)
        R = [1, 0] + h * h * X
        Y, dY, ddY = series(z[2 + 2 * n :], inner, t)
        y = [1, 0] + rho**3 * Y
        a = rot(t, y)
        b = np.roll(a, -4 * n, axis=0)
        if output:
            # Subtract the circular backgrounds algebraically.
            inner_norm = 2 * Y[:, 0] + rho**3 * norm2(Y)[:, 0]
            outer_norm = 2 * X[:, 0] + h * h * norm2(X)[:, 0]
            osc = (
                h * h * outer_norm
                + rho**5 * (inner_norm + np.roll(inner_norm, -4 * n)) / 2
            ) / rho**7
            return np.ptp(osc), 2 * np.mean(osc * np.cos(4 * t))
        FR, Fa = 0, 0
        for i in (-1, 1):
            for j in (-1, 1):
                u = grav(R + rho * (i * a + j * b) / 2)
                FR += u
                Fa += rho * i * u / 2
        o = ell**2 * ddX + 2 * ell * h * om * turn(dX) - om**2 * R - FR
        u = rho**3 * (2 * Y[:, [0]] + rho**3 * norm2(Y))
        mult = 2 * k + rho**3 * k * k - np.expm1(-1.5 * np.log1p(u)) / rho**3
        v = ell**2 * ddY + 2 * ell * mu * turn(dY) - mult * y - rot(-t, Fa) / rho**2

        def proj(a, f):
            m = t[:, None] * f
            return np.r_[
                a[:, 0].mean(),
                2 * (a[:, 0] @ np.cos(m)) / len(t),
                2 * (a[:, 1] @ np.sin(m)) / len(t),
            ]

        return np.r_[proj(o, outer), proj(v, inner)]

    init = np.zeros(2 + 6 * n)
    init[0] = 2.0
    res = root(calc, init, options=dict(eps=1.0e-10, xtol=1.0e-10))
    err = max(abs(res.fun))
    assert err < 2e-10
    return calc(res.x, True), err


if __name__ == "__main__":
    exact()
    for r in (0.20, 0.18, 0.175, 0.12, 0.08, 0.035, 0.016, 0.008, 0.004, 0.002):
        (a, _), e = orbit(r, 3)
        (b, c), f = orbit(r, 6)
        print(
            f"rho {r:5.3f}  osc/rho^7: {a:.9f} {b:.9f}  cos4 {c:.9f}  residual {max(e, f):.2g}"
        )
        assert abs(a - b) < 1.0e-4
    assert abs(b - 49 / 512) < 0.001
    for n in (3, 6):
        r = brentq(lambda x: orbit(x, n)[0][1], 0.175, 0.18)
        (v, h4), e = orbit(r, n)
        print(f"cancelled fourth mode: n {n} rho {r:.11f}  remaining osc/rho^7 {v:.8g}")
        assert abs(h4) < 1e-9 and v > 1e-8
