"""Exact algebra spot checks, independent of the Arb obstruction calculation."""

from math import comb, factorial
import sympy as s


def prod(n, k):
    return factorial(n) // factorial(n - k) if n >= k else 0


def symbol():
    # Apply the original operator to z^a w^b and the highest
    # velocity monomial p^k q^ell (zq-wp)^j, without Euler operators.
    tests = bad = 0
    for N in range(1, 13):
        for j in range(N + 1):
            for k in range(N - j + 1):
                ell = N - j - k
                for a in range(N + 4):
                    for b in range(N + 4):
                        left = sum(
                            comb(j, h)
                            * (-1) ** (ell + j)
                            * (k - ell + 2 * h - j)
                            * prod(a + j - h, ell + j - h)
                            * prod(b + h, k + h)
                            for h in range(j + 1)
                        )
                        E = a + b - k - ell
                        v = (-1) ** ell * prod(a, ell) * prod(b, k)
                        first = (-1) ** j * prod(E + N + 1, j) * (k - ell) * v
                        second = (
                            0
                            if not j
                            else (-1) ** (j - 1)
                            * prod(E + N + 1, j - 1)
                            * j
                            * (a - b)
                            * v
                        )
                        assert left == first + second
                        bad += left != first - second
                        tests += 1
    assert bad > 0
    print("degree 1..12, monomial cases", tests, "wrong relative sign detected", bad)


def direct():
    x, y, u, v, r, t = s.symbols("x y u v r t", real=True)
    b = s.cosh(x) + s.cos(y)
    F = -(u**2) / 2 + s.sin(y) * u + s.sinh(x) * v + b**2 / 2

    def flow(F, B):
        return s.expand(
            u * F.diff(x) + v * F.diff(y) + B * (v * F.diff(u) - u * F.diff(v))
        )

    assert flow(F, b) == 0
    assert flow(F, s.cosh(x) + s.cosh(y)) != 0
    V = s.sin(t) * s.cosh(x) + s.sinh(t) * s.cos(y)
    assert sum(V.diff(a, 2) for a in [x, y, t]) == 0 and V.diff(t).subs(t, 0) == b
    assert (u * F.diff(v) - v * F.diff(u)).subs({x: 1, y: 0, u: 1, v: 0}) == s.sinh(1)
    print("mixed signs: Maxwell, Lorentz, independence; changed profile fails")

    z, w = s.symbols("z w")

    def D(a):
        return a.diff(z, w)

    g = s.Function("B")(z, w)
    h, d, a, c, e = s.symbols("h d a c e", real=True)
    S = (a * w * w + (e - s.I * d) * w + c + s.I * h) / 2
    T = (a * z * z + (e + s.I * d) * z + c - s.I * h) / 2

    def M(b):
        return (S * b).diff(w, 2) - (T * b).diff(z, 2)

    def J(b):
        return S.diff(w) * b.diff(w) - T.diff(z) * b.diff(z)

    assert s.expand(D(M(g)) - M(D(g)) - J(D(g))) == 0
    assert s.expand(D(J(g)) - J(D(g))) == 0
    print("quadratic commutators: verified on an arbitrary germ")

    # Both contours: J + (R U)* applied to e^(rho*(z/xi+w*xi))
    # times angular weight is a total derivative -xi*d/dxi.
    xi = s.symbols("xi", nonzero=True)
    p, q = s.symbols("p q")
    U = (p**3 - q**3) / (p * q)
    RU = p * U.diff(p) - q * U.diff(q)
    shape = r * (z / xi + w * xi + xi**3 + xi**-3)
    result = z * shape.diff(z) - w * shape.diff(w) + RU.subs({p: r * xi, q: -r / xi})
    assert s.cancel(result + xi * shape.diff(xi)) == 0
    assert s.cancel(result - xi * shape.diff(xi)) != 0
    print("angular and negative-ray kernel identity; reversed sign fails")

    # Local one-mode compatibility after factoring out dependencies in t.
    Y = s.symbols("Y")
    R = s.Function("R")(w, Y)

    def W(f):
        return f.diff(w) - R * f.diff(Y)

    T = R.diff(Y) / Y
    f1, f2 = s.Function("f1")(w), s.Function("f2")(w)
    want = (
        (f1.diff(w) + f1**2) / Y - (f2.diff(w) + 2 * f1 * f2) / Y**3 - 3 * f2**2 / Y**5
    )
    assert s.cancel(W(T).subs(R, f1 * Y + f2 / Y).doit() - want) == 0
    print("one-mode exceptional Laurent coefficients verified")


if __name__ == "__main__":
    direct()
    symbol()
