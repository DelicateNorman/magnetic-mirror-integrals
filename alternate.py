"""Independent real quadrature and series reversion via Lagrange coefficients."""

from math import comb, factorial
from mpmath import mp

mp.dps = 160
n = 16


def moments(r):
    # Put t = exp(x), exploit reflection, and truncate |x| at 3.
    a = [
        2
        * mp.quad(
            lambda x: mp.cosh(j * x) * mp.exp(-2 * r * mp.cosh(3 * x)),
            [0, mp.mpf("0.25"), 1, 2, 3],
        )
        for j in range(4)
    ]
    for j in range(1, 2 * n - 1):
        a.append(a[abs(j - 3)] + mp.mpf(j) * a[j] / (3 * r))
    return a


def conv(f, g):
    h = [mp.zero] * (n + 1)
    for i, u in enumerate(f):
        if u:
            for j in range(n + 1 - i):
                if g[j]:
                    h[i + j] += u * g[j]
    return h


def times(f, g):
    h = [[mp.zero] * (n + 1) for _ in range(n + 1)]
    for i, a in enumerate(f):
        for j, b in enumerate(g[: n + 1 - i]):
            h[i + j] = [v + w for v, w in zip(h[i + j], conv(a, b))]
    return h


def axis(b):
    # z0(w) has B(z0(w),w)=B(0,0).
    y = [mp.zero] * (n + 1)
    for k in range(1, n + 1):
        res = b[k][:]
        for i in range(k - 1, -1, -1):
            res = [u + v for u, v in zip(conv(res, y), b[i])]
        y[k] = -res[k] / b[1][0]
    powers = [[mp.one] + [mp.zero] * n]
    for _ in range(n):
        powers.append(conv(powers[-1], y))
    a = []
    for i in range(n + 2):
        out = [mp.zero] * (n + 1)
        for j in range(n + 1):
            add = conv(b[i + j], powers[j])
            out = [u + comb(i + j, j) * v for u, v in zip(out, add)]
        a.append(out)
    assert max(map(abs, a[0][1:])) < mp.mpf("1e-130")
    return a


def reconstruct():
    m1, m2 = moments(1), moments(2)
    b = [
        [
            (-1) ** (i + j)
            * (m1[abs(i - j)] + 2 ** (i + j) * m2[abs(i - j)])
            / (factorial(i) * factorial(j))
            for j in range(n + 1)
        ]
        for i in range(2 * n + 2)
    ]
    a = axis(b)
    # x=z-z0(w); M=(U(x)-U(0))/(x*b0)-1
    M = [[v / ((i + 1) * b[0][0]) for v in row] for i, row in enumerate(a[:-1])]
    M[0][0] = mp.zero
    deriv = [[(i + 1) * v for v in row] for i, row in enumerate(a[1:])]

    # Horner evaluation of (1+M)^(-n-1). M has no constant term.
    def shift(p, c):
        return [[u + c * v for u, v in zip(row, dr)] for row, dr in zip(p, deriv)]

    cur = [[mp.zero] * (n + 1) for _ in range(n + 1)]
    for k in range(2 * n, -1, -1):
        cur = shift(times(cur, M), (-1) ** k * comb(n + k, k))
    R = mp.matrix(n + 1)
    for j in range(1, n + 2):
        for i in range(n + 1):
            R[i, j - 1] = j * cur[n + 1 - j][i] / ((n + 1) * b[0][0] ** (n + 1))
        if j <= n:
            cur = times(cur, a[1:])
    det = mp.det(R)
    value = (
        det
        * b[0][0] ** ((2 * n + 1) * (n + 1))
        * b[1][0] ** (n * (n + 1) // 2)
        * factorial(n + 1) ** n
    )
    print("Lagrange determinant", mp.nstr(det, 35))
    print("transformed determinant", mp.nstr(value, 45))
    assert -8 < value * 10**565 < -7


if __name__ == "__main__":
    reconstruct()
