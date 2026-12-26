"""Numerical tests independent of the two certificates."""

import mpmath as m
import numpy as np


def need(t):
    if not t:
        raise ArithmeticError("numerical consistency check failed")


def galerkin(n):
    m.mp.dps = 70
    G = m.mpf(5) / 3
    beta = m.sqrt(1 + 1 / G) - 1

    def entry(i, j):
        u = beta + i
        v = beta + j
        s = u + v
        return (1 + G * u * v / (s + 3)), 1 / (s + 2), 1 / (s + 5)

    def E(i, j):
        x, y, z = entry(i, j)
        return x * (y + z) / 2

    def F(i, j):
        x, y, z = entry(i, j)
        return x * (y - z)

    def matrix(fn):
        return m.matrix([[fn(i, j) for j in range(n)] for i in range(n)])

    T = m.cholesky(matrix(lambda i, j: entry(i, j)[2])) ** -1
    eig, U = m.eigsy(T * matrix(E) * T.T)
    v = T.T * U[:, 0]
    return [
        float(x)
        for x in (
            eig[0],
            (v.T * matrix(F) * v)[0],
            abs(v[0]),
            G * (1 + beta) * v[0] ** 2,
        )
    ]


def profile(b, steps, w=None, vector=False):
    # Linear elements with exact-order quadrature on both sides of the interface.
    if w is None:
        w = 0.5 / (1 - b * b)
    eta = 1 - w
    C = eta + w * b**-3
    nodes = np.r_[
        np.linspace(0, b, steps + 1), np.linspace(b, 1, steps + 1)[1:]
    ].astype(np.longdouble)
    R = np.diff(nodes)
    us, ws = np.polynomial.legendre.leggauss(4)
    M = 2 * steps
    numbers = [np.zeros((3, M + 1), np.longdouble) for _ in range(2)]
    for u, W in zip((us + 1) / 2, ws / 2):
        r = nodes[:-1] + R * u
        den = np.where(r < b, C, eta)
        mass = np.where(r < b, C * r**3, w + eta * r**3)
        P = eta * (w * (1 / r - 1) + eta * (1 - r * r) / 2)
        P = np.where(
            r < b,
            eta * (w * (1 / b - 1) + eta * (1 - b * b) / 2)
            + C * C * (b * b - r * r) / 2,
            P,
        )
        for E, F, coef in [
            (den * r**4, 0.0, numbers[0]),
            (den * mass * r, 5 * P * r**4 / 3, numbers[1]),
        ]:
            coef[0, :M] += W * (R * E * (1 - u) ** 2 + F / R)
            coef[0, 1:] += W * (R * E * u * u + F / R)
            coef[1, :M] += W * (R * E * u * (1 - u) - F / R)

    def sturm(x, want=False):
        d, off, _ = numbers[1] - x * numbers[0]
        for i in range(M):
            if d[i] <= 0:
                return False
            d[i + 1] -= off[i] ** 2 / d[i]
        if want:
            v = np.ones(M + 1)
            for i in reversed(range(M)):
                v[i] = -v[i + 1] * off[i] / d[i]
            return v
        return d[-1] > 0

    l, h = 0.0, 4.0
    need(sturm(l) and not sturm(h))
    for _ in range(46):
        x = (l + h) / 2
        if sturm(x):
            l = x
        else:
            h = x
    if vector:
        return nodes, sturm(l, True)
    return (l + h) / 2


def main():
    f = galerkin(16)
    g = galerkin(24)
    need(max(abs(a - b) for a, b in zip(f, g)) < 1e-9)
    l, j, k, A = g
    need(1.64093372632 < l < 1.64093372634)
    print("Half-inertia Galerkin", *[round(u, 8) for u in g])
    for b in (1 / 8, 1 / 16, 1 / 32, 1 / 64):
        C = 1 + 0.5 * (b**-3 - 1) / (1 - b * b)
        a = (0.5 / C) ** (1 / 3)
        coarse = profile(b, 1400)
        fine = profile(b, 2800)
        need(0 < coarse - fine < 2e-6 and fine > l + 0.5 * j * a * a)
        rem = (fine - l - 0.5 * j * a * a) / a ** (2 + 2 * (np.sqrt(1.6) - 1))
        print(
            "Saturated b",
            b,
            "frequency squared",
            round(fine, 6),
            "scaled residual",
            round(rem, 3),
        )
    w = (1 / 20) ** 3 / (1 - (1 / 20) ** 3)
    gap = profile(1 / 20, 400, w) - profile(0.5, 400, w * (1 - 1 / 400) * 4 / 3)
    need(gap > 1.2e-7)
    print("Independent check of the finite comparison passed")


if __name__ == "__main__":
    main()
