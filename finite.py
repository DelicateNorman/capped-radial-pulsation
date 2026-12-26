"""Verify a strict finite-cap comparison with an ordinary two-layer trial."""

from fractions import Fraction as Q
import json
from pathlib import Path

G = Q(5, 3)


def need(ok):
    if not ok:
        raise ValueError("failed or inconclusive comparison")


def trial(w, b):
    p = 1 - w * (1 - b * b)
    j = w * w * ((b**-3 - 1) ** 2 * b**5 / 5 + 1 / b - 1 - (1 - b * b) + (1 - b**5) / 5)
    return 1 + 3 * (1 - p) / (2 * p) + 5 * j / (6 * p)


def verify(data):
    need(type(data) == list and len(data) == 6 and all(type(x) == str for x in data))
    C, b, p, t, lb, ub = map(Q, data)
    need(C > 1 and 0 < b < Q(1, 2) and 0 < t < 1 and 0 < p < 1)
    w = (C - 1) * b**3 / (1 - b**3)
    need(0 < w < 1 and p == 1 - w * (1 - b * b))
    q = (1 - p) / (1 - t * t)
    need(0 < q < 1 and 1 + q * (t**-3 - 1) <= C)
    eta = 1 - w
    T = trial(w, b)
    need(C * (C - T) * b**5 / 5 <= w * b * b / 2)
    K = 2 * C / (G * eta) * (Q(1, 18) + Q(7, 3))
    need(K * (T - 1) < 1)
    B = (
        2
        / (G * eta)
        * (
            C**2 * (C - T) ** 2 * b**7 / (175 * (1 - b * b))
            + w**2 / 6
            + w * (T - eta) / 2
        )
    )
    need(T - 5 * B / (p * (1 - K * (T - 1))) > lb > ub > trial(q, t))


def main():
    data = json.loads(Path(__file__).with_name("finite.json").read_text())
    verify(data)
    print("Strict finite-cap reversal passed at inertia", data[2])
    tests = [
        (0, "1"),
        (1, "1/21"),
        (2, "1/2"),
        (3, "1/1000"),
        (3, "1/20"),
        (4, "1.00018725"),
        (5, "1.00018708"),
    ]
    for i, value in tests:
        bad = data.copy()
        bad[i] = value
        try:
            verify(bad)
        except ValueError:
            continue
        raise RuntimeError("altered example accepted")
    print(len(tests), "altered examples rejected")


if __name__ == "__main__":
    main()
