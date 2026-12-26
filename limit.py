"""Two Frobenius solutions and a sign enclosure for the ground frequency."""

from flint import arb as R, ctx


def need(t):
    if not t:
        raise ArithmeticError("failed enclosure")


def inside(la, G, beta, N):
    u = [R(1)]
    for j in range(1, N + 1):
        x = beta + j
        c = G * (x - 1) * (x + 2) * u[-1]
        if j >= 3:
            c += (G * (x - 3) * (x + 2) + 2 - 4 * la) * u[-3]
        u.append(c / (2 * G * x * (x + 2) - 2))
    return u


def outside(la, G, M):
    v = [R(1)]
    A = [0, 4, -15, 22, -16, 6, -1]
    B = [
        4 - 4 * la,
        -2 - 4 * (2 - 4 * la),
        6 * (2 - 4 * la),
        -4 * (2 - 4 * la),
        2 - 4 * la,
    ]
    need(
        sum(R(abs(A[k])) * 8 ** (1 - k) / 4 for k in range(2, 7))
        + sum(abs(B[k]) * 8 ** (-1 - k) / (4 * G) for k in range(5))
        < 1
    )
    for j in range(1, M + 1):
        vj = sum(B[i] * v[j - 1 - i] for i in range(min(j, 5)))
        vj -= (
            G
            * j
            * sum(A[k] * (j + 1 - k) * v[j + 1 - k] for k in range(2, min(7, j + 1)))
        )
        v.append(vj / (4 * G * j * j))
    return v


def series(a, x, growth):
    q = x * growth
    n = len(a)
    need(0 < q < 1)
    tail = q**n / (1 - q)
    d_tail = tail * (n + q / (1 - q)) / x
    need(sum(abs(a[j]) * x**j for j in range(1, n)) + tail < 1)
    V = sum(a[j] * x**j for j in range(n)) + R(0, tail.upper())
    D = sum(j * a[j] * x**j for j in range(1, n)) / x + R(0, d_tail.upper())
    need(V > 0)
    return V, D


def W(la):
    need(1 < la < 2)
    G = R(5) / 3
    beta = (1 + 1 / G).sqrt() - 1
    r = R(9) / 10
    C, D = series(inside(la, G, beta, 440), r, 1)
    T, U = series(outside(la, G, 240), 1 - r, 8)
    return beta / r + D / C + U / T


def main():
    ctx.prec = 1024
    l = R("1.64093372632")
    h = R("1.64093372634")
    need(W(l) > 0 and W(h) < 0)
    print("Half-inertia comparison passed between 1.64093372632 and 1.64093372634")


if __name__ == "__main__":
    main()
