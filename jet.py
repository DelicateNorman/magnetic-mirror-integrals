"""Truncated bivariate Taylor jets with ordinary coefficients and Arb balls."""

from math import factorial
from flint import arb, arb_poly, arb_mat


def plus(a, b, m):
    return [(a[i] + b[i]).truncate(m + 1 - i) for i in range(m + 1)]


def scale(a, c):
    return [v * c for v in a]


def mul(a, b, m):
    return [
        sum((a[k] * b[i - k] for k in range(i + 1)), arb_poly()).truncate(m + 1 - i)
        for i in range(m + 1)
    ]


def dz(a):
    return [a[k] * k for k in range(1, len(a))]


def dw(a):
    return [v.derivative() for v in a[:-1]]


def mode(r, m):
    # z^i w^j coefficient, r = rho > 0 in (19).
    vals = [arb(2 * r).bessel_k(arb(k) / 3) * 2 / 3 for k in range(m + 1)]
    return [
        arb_poly(
            [
                vals[abs(i - j)] * (-r) ** (i + j) / (factorial(i) * factorial(j))
                for j in range(m + 1 - i)
            ]
        )
        for i in range(m + 1)
    ]


def matrix(field, n):
    # k applications leave total degree 2*n+1-k. Trailing dummy
    # polynomials allow out-of-range coefficient indices to mean zero.
    m = 2 * n + 1
    zero = [arb_poly() for _ in range(m + 1)]
    bz = dz(field)
    bw = dw(field)
    # c[1,1]=B_z, with k=1. c[0] and c[-1] are dummies.
    c = [zero, bz, zero]
    for k in range(1, n + 1):
        m = 2 * n - k
        nxt = [zero]
        for j in range(1, k + 2):
            inner = plus(dz(c[j]), mul(bz, c[j - 1], m), m)
            nxt.append(
                plus(mul(field, inner, m), scale(mul(bz, c[j], m), 1 - 2 * k), m)
            )
        c = nxt + [zero]
    c = c[1:-1]
    assert m == n
    rows = [[v[0][0] for v in c]]
    for m in range(n - 1, -1, -1):
        c = [plus(mul(bz, dw(v), m), scale(mul(bw, dz(v), m), -1), m) for v in c]
        rows.append([v[0][0] for v in c])
    return arb_mat(rows)


def candidate(n):
    m = 2 * n + 1
    b = plus(mode(1, m), mode(2, m), m)
    return b, matrix(b, n)
