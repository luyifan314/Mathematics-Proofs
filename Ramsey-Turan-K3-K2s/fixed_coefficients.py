#!/usr/bin/env python3
"""Exact finite checks for the fixed-independence-ratio paper (Python 3).

Verify the three small seed graphs, the cloning coefficients and sufficient
lower-bound ranges, the two numerical K6 envelopes, and the arithmetic of
the matching templates. The matching sizes and singleton counts are inputs
from the separate graph certificates. This script does not certify stability,
the asymptotic constructions, or a numerical range for the K6 upper bound.
"""
from fractions import Fraction as F


def check(condition, name):
    if not condition:
        raise ValueError(name)


def seed(r, steps):
    # Simple circulant. Count each subset once, including the empty set.
    adj = [{(i + sign * d) % r for d in steps for sign in (-1, 1)}
           for i in range(r)]
    edges = [(i, j) for i in range(r) for j in adj[i] if i < j]
    check(all(not (adj[i] & adj[j]) for i, j in edges), "triangle")
    sizes = [0] * (r + 1)
    for mask in range(1 << r):
        vertices = [i for i in range(r) if mask >> i & 1]
        if all(j not in adj[i] for i in vertices for j in vertices if i < j):
            sizes[len(vertices)] += 1
    # Use consecutive pairs, followed by a singleton for odd r.
    check(all(i + 1 in adj[i] for i in range(0, r - 1, 2)), "partition")
    return len(edges), max(i for i, n in enumerate(sizes) if n), (r + 1) // 2


def cloning(s, r, steps, m, t, expected):
    a = s - 1
    check(seed(r, steps) == (m, a, t), f"seed of K{2*s}")

    def data(b):
        u, x = 1 - s*b, (1 - b)/a
        d = r*x - u
        return u, x, d, d/2 + m*x*x + r*b*x

    L = (s + F(r, a))/2 - F(2*m, a*a)
    Q = F(r, a) - F(m, a*a)
    check(Q > 0, "concavity")
    # Three distinct evaluations prove each identity of degree at most two.
    for w in (F(0), F(1, 2*s), F(1, s)):
        c = data(w)[3]
        check(c == data(F(0))[3] + L*w - Q*w*w, "quadratic expansion")
        if s == 3:
            check(c == 2 + w/4 - 5*w*w/4 == F(161, 80) - 5*(w - F(1, 10))**2/4,
                  "C5 square completion")
    b = min(F(1, s), max(F(0), L/(2*Q)))
    u, x, d, c = data(b)
    T = max(6, d + 2*max(4, t + u + r*b))
    delta = F(1)/((r + 1)*T)
    D = F(r, 2*(r + 1))
    check((b, u, x, d, c, T, delta, D) == expected, f"K{2*s} parameters")
    print(f"K{2*s}: alpha={a}, m={m}, t={t}, b={b}, u={u}, x={x}, d={d}, "
          f"D={D}, C={c}, T >= {T}, 0 < delta <= {delta} (lower bound)")


def upper_envelopes():
    def bound(x, M):
        P = sum(v*x[(i + 2) % 5] for i, v in enumerate(x))
        return 1 + sum(x) - P - M/2

    # Polynomial identities, of degree at most two in each variable.
    grid = (F(0), F(1, 2), F(1))
    for M in grid:
        check(bound([M]*5, M) == F(161, 80) - 5*(M - F(9, 20))**2, "small M")
        for y in grid:
            check(bound([M, 1-M, y, 1-y, 1-M], M) == 2 - M*(M - F(1, 2)),
                  "large M")
    print("K6: both envelope identities hold, optimum M=9/20, C=161/80")


def matching(q, singles, pairs, D, quadratic):
    # Optimal singleton and paired masses are proportional to 1 and 2/3.
    p = F(1)/(singles + F(4*pairs, 3))
    h = 2*p/3
    check(singles*p + 2*pairs*h == 1, "normalisation and linear term")
    check((1 - singles*p*p - 3*pairs*h*h)/2 == D, "matching density")
    check(-F(pairs, 2) == quadratic, "matching loss")
    print(f"K{q}: matching arithmetic D={D}, linear=1/2, quadratic={quadratic}")


if __name__ == "__main__":
    cloning(2, 2, (1,), 1, 1, (0, 1, 1, 1, F(3, 2), 9, F(1, 27), F(1, 3)))
    cloning(3, 5, (1,), 5, 3, (F(1, 10), F(7, 10), F(9, 20), F(31, 20),
                              F(161, 80), F(199, 20), F(10, 597), F(5, 12)))
    cloning(5, 13, (1, 5), 26, 7, (F(1, 5), 0, F(1, 5), F(13, 5),
                                    F(143, 50), F(109, 5), F(5, 1526), F(13, 28)))
    upper_envelopes()
    matching(8, 4, 4, F(25, 56), -2)
    matching(12, 13, 4, F(26, 55), -2)
    matching(14, 18, 4, F(67, 140), -2)
    matching(16, 22, 5, F(83, 172), -F(5, 2))
