"""Diagnostic only: complex-step Jacobian, Cauchy coefficients and inertial flow."""

import numpy as np
from scipy.optimize import brentq, root
from scipy.integrate import solve_ivp


def field(q):  # Interlaced Cartesian coordinates
    q = q.reshape(-1, 4, 3)
    d = q[:, None, :, :] - q[:, :, None, :]
    r = np.sqrt((d * d).sum(-1) + np.eye(4))
    return (d / r[:, :, :, None] ** 3).sum(2).reshape(-1, 12), (
        (1 / r).sum((1, 2)) - 4
    ) / 2


def config(x):
    p, z = x
    q = np.array([[p, 0, 0], [p + 1, 0, 0], [0, z, 0], [0, -z, 0]])
    return (q - q.mean(0)).ravel()


def bal(q):
    a, u = field(q)
    return q + a[0] * (q @ q / u[0])


c = root(lambda x: bal(config(x))[[0, 7]], [0.56, 0.86], tol=1e-12)


def line(v):
    return np.array([[-1.0, 0, 0], [-v, 0, 0], [v, 0, 0], [1, 0, 0]]).ravel()


scale = brentq(lambda s: bal(line(s))[3], 0.30, 0.34)
tri = np.array(
    [[1.0, 0, 0], [-0.5, np.sqrt(0.75), 0], [-0.5, -np.sqrt(0.75), 0], [0, 0, 0]]
).ravel()
J = np.kron(np.eye(4), np.array([[0.0, -1, 0], [1, 0.0, 0], [0, 0, 0]]))
Id = np.eye(12)


def coeff(X, m, s, g, L, r):
    circle = r * np.exp(2j * np.pi * np.arange(96) / 96)
    q = sum(circle[:, None] ** i * x for i, x in enumerate(X))
    a, u = field(q)
    f = g * u + 0.5 * (q * q).sum(1)
    y = (f / circle**m).mean()
    a = (g * a / circle[:, None] ** m).mean(0)
    w = np.linalg.solve((m * s) ** 2 * Id + 2 * m * s * J - L, a)
    return y, w


def harmonic(v, k, s, g, L, q, r):
    X = [q, v]
    for m in range(2, k + 1):
        h, w = coeff(X, m, s, g, L, r)
        X.append(w)
    return h


def integrate(q, g, v, w, d):
    x = q + d * v.real + d * d * (w.real - q / 4)
    x = x * np.sqrt(q @ q / (x @ x))
    y = J @ x - d * v.imag - 2 * d * d * w.imag
    y -= x * (x @ y) / (x @ x)
    y *= np.sqrt(g * field(x)[1][0] / (y @ y))

    def ode(t, z):
        return np.r_[z[12:], g * field(z[:12])[0][0]]

    a = solve_ivp(
        ode,
        (0, 1.5),
        np.r_[x, y],
        method="DOP853",
        atol=1e-15,
        rtol=3e-14,
        max_step=0.026,
        t_eval=np.linspace(0, 1.5, 301),
    )
    assert a.success
    return np.ptp((a.y[:12] ** 2).sum(0))


def check(name, q):
    err = np.max(abs(bal(q)))
    assert err < 2e-13
    g = (q @ q) / field(q)[1][0]
    L = g * field(q + Id * 1.0e-22j)[0].imag.T / 1.0e-22 - J @ J
    p = np.arange(12) % 3 != 2
    A = np.block([[np.zeros_like(L), Id], [L, -2 * J]])
    Sel = np.tile(p, 2)
    lam, V = np.linalg.eig(A[Sel][:, Sel])
    vert = np.linalg.eigvalsh(-L[~p][:, ~p])
    print(
        name, "balance error %.2g" % err, "extra vertical", np.sqrt(vert[vert > 1.001])
    )
    vals = []
    for s, col in zip(lam, V.T):
        if abs(s.real) > 1e-6 or s.imag < 1.0e-4 or abs(s.imag - 1) < 1.0e-4:
            continue
        v = np.zeros(12, dtype=complex)
        v[p] = col[:8] / np.linalg.norm(col[:8])
        if name == "triangle":
            values = [abs(harmonic(v, 3, s, g, L, q, r)) for r in (0.11, 0.14)]
            assert abs(values[0] - values[1]) < 2e-9
            a = values[0]
        else:
            a = abs(v @ L @ v)
        vals.append((s.imag, a))
    vals.sort()
    print("in-plane", [(round(float(x), 10), round(float(y), 10)) for x, y in vals])
    refs = dict(
        square=[],
        line=[1.974025223, 3.683040422],
        kite=[0.2070446076],
        triangle=[0.35471064081, 0.16531842914],
    )
    assert np.allclose([a for s, a in vals], refs[name], rtol=0, atol=2e-8)
    if name == "line":
        return
    v = np.zeros(12, dtype=complex)
    v[2::3] = q[::3] - 1j * q[1::3]
    k = 6 if name == "triangle" else 4
    expected = dict(
        square=0.105498157267464, kite=0.155520832651701, triangle=-0.284930357210411
    )[name]
    hs = [harmonic(v, k, 1j, g, L, q, r) for r in (0.13, 0.18)]
    print("spatial", k, " ".join("%.11f" % x.real for x in hs))
    assert max(abs(y - expected) for y in hs) < 3e-8
    flip = harmonic(v.conj(), k, 1j, g, L, q, 0.15)
    assert abs(flip) < 3e-8
    if name == "triangle":
        w = 2 * coeff([q, v / 2], 2, 1j, g, L, 0.1)[1]
        data = [integrate(q, g, v, w, d) for d in (0.16, 0.08, 0.04, 0.02)]
        print("direct inertial oscillations", *[f"{v:.6g}" for v in data])
        print("halving ratios", np.array(data[:-1]) / data[1:])
        assert 60 < data[-2] / data[-1] < 68


if __name__ == "__main__":
    for name, q in dict(
        square=config([-0.5, 0.5]), line=line(scale), kite=config(c.x), triangle=tri
    ).items():
        check(name, q)
