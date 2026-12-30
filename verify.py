#!/usr/bin/env python3
"""Exact finite checks for the weak endpoint and operator-distance estimates.

Use Python 3.9 or later, with assertions enabled. No external data or modules
are required. The default runs all checks. The smaller --certificate selection
checks symbolic identities, finite examples and coefficient signs. Neither
selection proves the analytic estimates for arbitrary maps or controls.
"""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import comb, factorial, isqrt, lcm, prod

# Cubic, minor and moment inequalities, followed by auxiliary examples.


def cubic():
    # Intersect the Frobenius sphere with rational rays from (1,1,1).
    cases = 0
    for v in product(range(-7, 8), repeat=3):
        if not any(v):
            continue
        d = sum(x * x for x in v)
        a, b, c = [d - 2 * sum(v) * x for x in v]
        assert a * a + b * b + c * c == 3 * d * d
        # Both extremal pairings, denominators cleared. Signs/permutations
        # are included by the other rays or via the signed parametrization.
        for s, t in product([-1, 1], repeat=2):
            x, y, z = a * s, b * t, c * s * t
            pair = d * (x + y) * (d + z)
            assert pair <= 3 * d**3 + x * y * z
            assert pair + d * (z * d + x * y) <= 5 * d**3 + x * y * z
            cases += 1
    # Obstruction to the pointwise matrix inequality in dimension five.
    z = [Q(8, 7)] * 3 + [Q(2, 7), Q(1)]
    A = [1] * 4 + [Q(1, 20)]
    D = prod(z)
    assert sum(x * x for x in z) == 5
    gap = 5 + 3 * D + 2 * prod(A) - sum(y * (x + D / x) for x, y in zip(z, A))
    assert gap == -Q(883, 48020)
    print("cubic signed cases", cases, "| n=5 comparison gap", gap)


def minors_and_moments():
    count = 0
    for n in range(3, 10):
        k, l = n // 2, n - n // 2
        a = Q(k, n)
        for xs in [
            (Q(1, 2),) * i + (Q(3, 4),) * j + (Q(1),) * (n - i - j)
            for i in range(n + 1)
            for j in range(n - i + 1)
        ]:
            d = prod(xs)
            m = [prod(x) for x in combinations(xs, k)]
            for r in [Q(1, 5), Q(1, 2), Q(7, 8)]:
                u, v = r**k, r**l
                q2 = a * (u + d * v) ** 2 + (1 - a) * (d * u + v) ** 2
                assert sum((u * d / x + v * x) ** 2 for x in m) <= len(m) * q2
                diff = (d + u * v) ** 2 - q2
                assert diff == (
                    d * d * (a * (1 - v * v) + (1 - a) * (1 - u * u))
                    - a * u * u * (1 - v * v)
                    - (1 - a) * v * v * (1 - u * u)
                )
                mean = a * (u + d * v) + (1 - a) * (d * u + v)
                assert q2 - mean**2 == a * (1 - a) * (1 - d) ** 2 * (u - v) ** 2
                count += 1
        for h, d in product([Q(1, 3), Q(49, 10), Q(n), Q(7)], [Q(1, 2), Q(2, 3)]):
            raw = d / h + 1 / (h + n) - (a + (1 - a) * d) / (h + k) - (1 - a + a * d) / (h + l)
            val = k * l * (n + 2 * h) / (n * h * (h + k) * (h + l)) * (d - h / (h + n))
            assert raw == val
            if n % 2 and n >= 5:
                theta = h * (1 - d) / (n * d)
                bound = (1 - (1 - a) * k / (k + 3)) / (k * (k + 2))
                assert bound < Q(1, k * (k + 2))
                if theta < 1:
                    loss = (
                        (1 - d) ** 2
                        * bound
                        / n
                        * k
                        * (k + 1)
                        * (k + 2)
                        / ((h + k) * (h + k + 1) * (h + k + 2))
                    )
                    assert loss / val == (
                        theta
                        / (1 - theta)
                        * bound
                        * (1 - d)
                        * (n + h)
                        * (k + 2)
                        / ((n + 2 * h) * (h + k + 2))
                    )
            assert d / h - (n - 1 + d) / (h + n - 1) + Q(n - 1, 1) / (h + n) == (n - 1) / (
                h * (h + n - 1)
            ) * (d - h / (h + n))
            if n == 3:
                assert d / h - (2 + d) / (h + 2) + 2 / (h + 3) == 2 * (d - h / (h + 3)) / (
                    h * (h + 2)
                )
            if n == 5 and h == Q(49, 10) and d == Q(1, 2):
                loss = (
                    a
                    * (1 - a)
                    * (1 - d) ** 2
                    / ((a + (1 - a) * d) * (h + k) * (h + k + 1) * (h + k + 2))
                )
                assert val > loss
                print("n=5 K=2 p=9.9 lower bound on I", val - loss)
        for K in (Q(3, 2), Q(2), Q(1000, 499), Q(7)):
            h = n / (K - 1)
            d = 1 / K
            assert d == h / (n + h)
            for x in [Q(1, 10), Q(1, 2), Q(9, 10), Q(1)]:
                # Initial integral divided by x^h, evaluated at the endpoint.
                v = d / h - (n - 1 + d) * x ** (n - 1) / (h + n - 1) + (n - 1) * x**n / (h + n)
                assert v > 0 if x < 1 else v == 0
                if n % 2 == 0:
                    v = d / h - (1 + d) * x**k / (h + k) + x**n / (h + n)
                    assert v > 0 if x < 1 else v == 0
    print("complementary-minor cases", count, "| endpoint profiles passed")


def shell():
    assert Q(5, 4) - Q(4, 5) > Q(2, 5) and Q(5, 4) ** 3 < 2
    assert Q(11, 10) - Q(10, 11) == Q(2, 5) * Q(21, 44)
    assert (1 - Q(4, 5) ** 3) ** 2 * (1 - Q(21, 44) ** 2) < Q(43, 100) ** 2
    assert Q(331, 1000) * (Q(7, 8) - Q(43, 100)) > Q(669, 2000) * Q(43, 100)
    x = Q(33, 100)
    assert Q(1, 25) + Q(8, 5) * (x * x / 2 - x**4 / 24) > Q(11, 10) ** 2 * (
        Q(1, 25) + Q(4, 5) / 16
    )
    a, err = Q(1, 1000), Q(8, 100000)
    assert (1 - 13 * a) * (1 - err) > Q(98, 100)
    assert (1 + 13 * a) / (1 - err) < Q(102, 100)
    assert Q(102, 98) ** 3 < 2
    print("shell and collar constants passed")


def sub(x, y):
    return tuple(a - b for a, b in zip(x, y))


def norm2(x):
    return sum(a * a for a in x)


def det(rows):
    return sum(
        (-1) ** sum(i > j for i, j in combinations(p, 2)) * prod(row[c] for row, c in zip(rows, p))
        for p in permutations(range(len(rows)))
    )


def tetrahedra():
    # A Cartesian shell patch made of three unit cubes. t=1, K=2.
    L, q = Q(10, 11), Q(2, 5)

    def image(x):
        a, b, c = x
        return (L * a, L * (b + q * max(0, min(1, a))), L * c)

    faces, volume, image_volume = {}, 0, 0
    for i, p in product(range(-1, 2), permutations(range(3))):
        origin = (i, 0, 0)
        vertices = [origin]
        for j in p:
            vertices.append(tuple(x + (k == j) for k, x in enumerate(vertices[-1])))
        V = [sub(x, origin) for x in vertices[1:]]
        W = [sub(image(x), image(origin)) for x in vertices[1:]]
        assert abs(det(V)) == 1 and det(W) / det(V) == L**3
        volume += abs(det(V)) / Q(6)
        image_volume += det(W) * det(V) / 6
        for face in combinations(vertices, 3):
            key = tuple(sorted(face))
            faces.setdefault(key, []).append(tuple(map(image, key)))
        shear = q if i == 0 else 0
        assert all(y == (L * a, L * (b + shear * a), L * c) for (a, b, c), y in zip(V, W))
        gram = ((1 + shear**2, shear, 0), (shear, 1, 0), (0, 0, 1))
        for cap in [Q(5, 4), 1 / L]:
            minors = [
                det([[cap**2 * (r == c) - gram[r][c] for c in I] for r in I])
                for j in (1, 2, 3)
                for I in combinations(range(3), j)
            ]
            assert all(x >= 0 for x in minors) == (cap == Q(5, 4) or i != 0)
        assert (L * Q(5, 4)) ** 3 < 2 * L**3
    assert volume == 3 and image_volume == 3 * L**3
    assert sum(len(v) == 2 for v in faces.values()) == 22
    assert all(1 <= len(v) <= 2 and v[0] == v[-1] for v in faces.values())
    x = (Q(-1, 100), Q(1, 10), Q(1, 2))
    y = (Q(101, 100), Q(9, 10), Q(1, 2))
    gap = norm2(sub(image(y), image(x))) - norm2(sub(y, x))
    assert gap == Q(111779, 302500)
    print("18 tetrahedra, 22 paired faces, exact signed volumes | trace gap", gap)


def bernstein():
    d, c = Q(499, 1000), Q(68, 25)
    assert sum(Q(1, factorial(j)) for j in range(6)) + Q(7, 6 * 720) < c
    assert [4 * (d - D) + (1 - d * d) * (1 + D) - c * (1 - D) for D in [-1, Q(1, 25)]] == [
        Q(139, 250),
        Q(72987, 12500000),
    ]
    # P=2-501/500+501/500*v*T(a/2)+(1-v^2)^2/2
    #                  -(1+v^2/2+v^6/2)*B(a), a=(1-v^4)/2.
    b = [Q(0)] * 27
    b[0], b[2], b[4] = Q(749, 500), -1, Q(1, 2)
    for i in range(6):
        for j in range(i + 1):
            x = Q((-1) ** j * comb(i, j), 2**i * factorial(i))
            if i < 5:
                b[4 * j + 1] += Q(501, 500) * x / 2**i
            for m, w in [(0, 1), (2, Q(1, 2)), (6, Q(1, 2))]:
                b[4 * j + m] -= w * x * (2 if i == 5 else 1)
    z = [Q(0), Q(0)]
    for x in b:
        z.append(x + 2 * z[-1] - z[-2])
    assert z[-2:] == [0, 0]
    z = z[2:-2]
    a = Q(3, 20)
    r = [
        (1 - a) ** i * sum(comb(j, i) * a ** (j - i) * z[j] for j in range(i, 25))
        for i in range(25)
    ]
    B = [sum(r[i] * Q(comb(j, i), comb(24, i)) for i in range(j + 1)) for j in range(25)]
    assert min(B) > Q(2, 1000)
    print("Bernstein floors", [int(1000 * x) for x in B])


def triangles():
    # Homogeneous polynomial, store A and B exponents (C implicit).
    class Poly(dict):
        def __add__(self, other):
            z = Poly(self)
            for k, v in other.items():
                z[k] = z.get(k, 0) + v
            return z

        def __sub__(self, other):
            return self + (-1) * other

        def __mul__(self, other):
            if type(other) == int:
                return Poly({k: other * v for k, v in self.items()})
            z = Poly()
            for (p, q), x in self.items():
                for (i, j), y in other.items():
                    key = p + i, q + j
                    z[key] = z.get(key, 0) + x * y
            return z

        __rmul__ = __mul__

        def __pow__(self, k):
            assert k > 0
            return prod([self] * k)

    def lin(v):
        return Poly(zip([(1, 0), (0, 1), (0, 0)], v))

    v0, v1, v2, v3, v4 = (100, 100), (45, 45), (45, 100), (45, 27), (100, 60)
    R = lin([100] * 3)
    for points in [(v0, v1, v2), (v0, v1, v3), (v0, v3, v4)]:
        E, X = map(lin, zip(*points))
        H = (
            3 * (X**2 - R**2) * (R + X) ** 3
            + 12 * (R - X) * R**2 * (R + X) ** 2
            + 4 * (R - X) ** 3 * R**2
        )
        U = 2 * E * R**3 - 2 * X**2 * R**2 + (3 * E - R) * X * R**2 - (R + E) * X**3
        V = E * (3 * R + E) * H * X * R - 3 * (R**2 - E**2) * U * (R + X) ** 3
        assert len(V) == 55 and min(V.values()) == 0
    d, c = Q(499, 1000), Q(68, 25)
    for y in [Q(11, 20), 2 * d]:
        assert y * 2 * (2 * d - y) / (2 * d + y) + (1 - d * d) * y / 2 > (c / 2 - 1) * (2 - y)
    print("3 triangles, 165 coefficients and logarithmic endpoints passed")


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def mixed_obstruction():
    # Only the unchanged two-minor branch of the abandoned comparison.
    a = [Q(1)] * 4 + [Q(1, 20)]

    def excess(x):
        m1 = sum(
            xi * (ai - xi) + ai * prod(x[:i] + x[i + 1 :]) for i, (xi, ai) in enumerate(zip(x, a))
        ) - 3 * prod(x)
        m2 = Q(3, 10) * (sum(xi * prod(a[:i] + a[i + 1 :]) for i, xi in enumerate(x)) + prod(x))
        cross = sum(
            prod(a[i] if i in t else x[i] for i in range(5)) for t in combinations(range(5), 2)
        ) / Q(10)
        return m1 / 10 + m2 - cross - prod(a)

    old = [Q(8, 7)] * 3 + [Q(2, 7), Q(1)]
    assert excess(a) == 0 and excess(old) == -Q(27543, 480200)
    # With x=(0,0,0,0,sqrt(5)), the excess is (61*sqrt(5)-110)/200.
    assert 61**2 * 5 > 110**2
    assert sum(prod(y) ** 2 for y in combinations(a, 2)) < 10
    print("mixed branch | old excess", excess(old), "| rank-one spike rejected")


def switching():
    # Construct stationary contacts using (80) rather than rounded optimizers.
    count = boundary = 0
    for k, h in product((2, 3, 5, 9), (1, 2, 5)):
        j = k + 1
        p = k + j + h
        q, c = Q(1, p - k), Q(p - j, p)
        assert q * (1 + p * c) == 1
        tests = []
        for x, y in product(range(-8, 9), repeat=2):
            E = Q(x, 8), Q(y, 8)
            if norm2(E) >= 1:
                continue
            R = (1 - norm2(E)) / (1 - E[0]) - q
            if R > 0:
                tests.append((E, R))
        # The lower endpoint may be stationary only with parallel H.
        tests += [((Q(1), Q(0)), R) for R in (q, Q(1), 2 - q)]
        for E, R in tests:
            H = R - E[0], -E[1]
            Y0 = H[0] + q, H[1]
            assert R - 1 - dot(E, H) + q * (1 - E[0]) == 0
            assert (R + q) * (1 - E[0]) == 1 - norm2(E)

            def ell(w):
                return norm2(w) - dot(E, w) ** 2

            assert ell(Y0) == 1 - norm2(E)
            assert ell(H) == (1 - 2 * q) * ell(Y0) + q * q * (1 - E[0] ** 2)
            assert ell(H) <= ell(Y0)
            assert max(norm2(H), norm2(Y0)) <= 1
            for r in (Q(1, 11), Q(2, 3), Q(99, 100), Q(1)):
                A = tuple(a * r**j for a in E)
                B = tuple(b * r**k for b in H)
                Y = (B[0] * (1 + (1 - r**h) / h) + q * r ** (p - j), B[1] * (1 + (1 - r**h) / h))
                assert r**k * (1 + (1 - r**h) / h) <= 1
                assert norm2(Y) <= 1 and ell(Y) <= 1 - norm2(E)
                assert 1 + dot(A, Y) >= 0
                assert norm2(tuple(a + b for a, b in zip(A, Y))) <= (1 + dot(A, Y)) ** 2
                count += 1
                boundary += norm2(E) == 1
        # Mere stationarity would allow w=1 at norm-one E. Reject it.
        r = 1 - q / 100
        assert (1 - r**j) * (r**k - 1 + q) > 0
        assert r**k * (1 + (1 - r**h) / h + q * r**h) > 1
    print("stationary switching tests", count, "| parallel boundary", boundary)


def improved_range():
    k, j, n, h, d = 2, 3, 5, Q(41, 75), Q(1, 10)
    p = n + h
    a = Q(k, n)
    old = k * j * (n + 2 * h) / (n * h * (h + k) * (h + j)) * (d - h / p) - a * (1 - a) * (
        1 - d
    ) ** 2 / ((1 + d) * (h + k) * (h + k + 1) * (h + k + 2))
    u, v = (k + j * d * d) / n, (j + k * d * d) / n
    new = d * d * (1 + 2 * j * k / (p * h)) ** 2 - u * v
    assert p == Q(416, 75)
    assert old == -Q(503250975, 232172736224)
    assert new == Q(624061881, 1136356000000)
    print("n=5 K=10 p=416/75 | old I upper", old, "| new squared margin", new)

    count = 0
    for k in range(2, 25):
        j, n = k + 1, 2 * k + 1
        s = k * j
        m, i = n - 2, k
        alpha = Q(i, m)
        assert s > n and alpha / (1 - alpha) == Q(j * (s - k), k * (s - j))
        assert comb(m, i) < comb(n, j)
        for f in (alpha, Q(1, 2), Q(j, n), Q(11, 15)):
            U = (1 - Q(j, s)) ** 2 + Q(j * j, s * s) * (1 - f) / f
            V = (1 - Q(k, s)) ** 2 + Q(k * k, s * s) * f / (1 - f)
            D = 1 - Q(n, s)
            assert D == (f * (1 - Q(j, s) / f) + (1 - f) * (1 - Q(k, s) / (1 - f)))
            gap = U * V - D * D * (1 + Q(2 * j * k, s * (s - n))) ** 2
            assert gap >= 0 and (gap == 0) == (f == alpha)
        for d in (Q(1, 100), Q(1, 6), Q(2, 5), Q(499, 1000), Q(9, 10)):
            u, v = (k + j * d * d) / n, (j + k * d * d) / n
            assert u * v - d * d == j * k * (1 - d * d) ** 2 / (n * n)
            assert 4 * u * v == (1 + d * d) ** 2 - (1 - d * d) ** 2 / (n * n)
            # Scalar comparison (83) really has a deficit at the desired endpoint.
            p = n / (1 - d)
            assert d * d * (1 + 2 * j * k / (p * (p - n))) ** 2 < u * v
            # Check normalized tangent at x0 independently using z=(x/x0)^(1/n).
            # 2 sqrt(sqrt(uv)*(z^(2k)+z^(2j))+2d*z^n) <= C0*(1+z^n).
            for z in (Q(1, 3), Q(19, 20), Q(1), Q(21, 20), Q(3)):
                L = 2 * (1 + z**n) ** 2 - 4 * (z ** (2 * k) + z ** (2 * j))
                M = 2 * d * ((1 + z**n) ** 2 - 4 * z**n)
                assert L >= 0 and M >= 0 and (L == M == 0) == (z == 1)
                count += 1

    def root_poly(x):
        return 3 * x**4 - 106 * x * x + 3

    assert root_poly(Q(1, 6)) > 0 > root_poly(Q(17, 100))
    print("tangent tests", count, "| endpoint families k=2,...,24")


def cylindrical_pair():
    # Direct 5D exterior differentiation of (84) before constant rescaling.
    # Coordinates 0,1,2 are active. Wedge each row with dx_3, and pad to ten.
    basis = list(combinations(range(5), 3))

    def add_wedge(row, axis, wedge, value):
        if axis not in wedge:
            key = tuple(sorted((axis,) + wedge))
            row[key] += (-1) ** sum(j < axis for j in wedge) * value

    def interior(wedge, v):
        for i, j in enumerate(wedge):
            yield wedge[:i] + wedge[i + 1 :], (-1) ** i * v[j]

    def wedge_contract(wedge, u, v):
        R = defaultdict(int)
        for part, c in interior(wedge, v):
            for j, b in enumerate(u):
                if b:
                    add_wedge(R, j, part, b * c)
        return R

    count = 0
    for a, b in product(range(-3, 4), repeat=2):
        den = 1 + a * a + b * b
        x = (Q(2 * a, den), Q(2 * b, den), Q(den - 2, den), Q(0), Q(0))
        assert norm2(x) == 1
        A, B = [], []
        for w in combinations(range(3), 2):
            W = w + (3,)
            proj = wedge_contract(W, x, x)
            for closed, rows, const, coeff, power in (
                (True, A, 1, -Q(3, 4), Q(3, 2)),
                (False, B, 0, Q(1), Q(1)),
            ):
                row = {I: const * (I == W) + coeff * proj[I] for I in basis}
                rows.append(tuple(row[I] for I in basis))
                resid = defaultdict(int)
                for i in range(3):
                    e = tuple(int(j == i) for j in range(5))
                    left = wedge_contract(W, e, x)
                    right = wedge_contract(W, x, e)
                    for I in basis:
                        val = -power * x[i] * row[I] + coeff * (
                            left[I] + right[I] - 2 * x[i] * proj[I]
                        )
                        if closed:
                            add_wedge(resid, i, I, val)
                        else:
                            for part, sign in interior(I, e):
                                resid[part] += sign * val
                assert not any(resid.values())
        A += [(0,) * 10] * 7
        B += [(0,) * 10] * 7
        assert sum(map(norm2, A)) / 3 == Q(3, 8)
        assert sum(map(norm2, B)) / 3 == Q(2, 3)
        AB = [[dot(r, s) / Q(3) for s in B] for r in A]
        assert sum(AB[i][i] for i in range(10)) == Q(1, 6)
        assert sum(map(norm2, AB)) == Q(1, 72)
        assert sum((AB[i][j] - Q(i == j, 60)) ** 2 for i, j in product(range(10), repeat=2)) == Q(
            1, 90
        )
        assert det([row[:3] for row in AB[:3]]) == 0
        assert any(
            AB[i][a] * AB[j][b] != AB[i][b] * AB[j][a]
            for i, j in combinations(range(3), 2)
            for a, b in combinations(range(3), 2)
        )
        count += 1
    print("5D closed/coclosed samples", count, "| rank 2 | squared matrix defect 1/90")


def sector_checks():
    count = exceptional = 0
    for k in range(2, 13):
        n, j = 2 * k + 1, k + 1
        for m in range(j + 1, n + 1):
            weights = {
                r: Q(comb(m, r) * comb(n - m, j - r), comb(n, j))
                for r in range(j + 1)
                if j - r <= n - m
            }
            assert sum(weights.values()) == 1
            assert sum(w * r / m for r, w in weights.items()) == Q(j, n)
            deviation = sum(w * abs(Q(n * r, m) - j) for r, w in weights.items())
            assert (deviation == 0) == (m == n)
            if n == 5 and m == 4:
                assert deviation == Q(3, 5)
                assert (Q(55, 6) + 2 * deviation**2) / 9 == Q(1483, 1350)
            for s in [n + Q(1, 100), j * k, 2 * n, 11 * n]:
                w = 1 / Q(s)
                A, B, D = j * w, k * w, 1 - n * w
                # Divide ell by sqrt(jk) to avoid irrational arithmetic.
                H0 = w * (2 - n * w)
                slope = -n * n * w * w / (2 * j * k)
                assert H0 - (Q(j, n) * slope) == 2 * w * (1 - k * w + w / (4 * k))
                assert H0 + (Q(k, n) * slope) == 2 * w * (1 - j * w + w / (4 * j))
                assert D * D + j * k * H0**2 == (k + j * D**2) * (j + k * D**2) / (n * n)
                for r in weights:
                    t = Q(r, m)
                    L = H0 + slope * (t - Q(j, n))
                    X, Y = t - A, 1 - t - B
                    R = t * (1 - t)
                    assert R - X * Y == A * (1 - B) * (1 - t) + B * (1 - A) * t
                    assert X + Y == D and L > 0
                    assert X - t * D == (n * t - j) * w
                    if -X * Y > R:
                        exceptional += 1
                        opt, minimum = -X * Y, -4 * X * Y
                    else:
                        opt, minimum = R, (R - X * Y) ** 2 / R
                    assert minimum >= k * j * L**2
                    for freq in (0, Q(1, 3), 2):
                        lhs = (opt + X * X + freq**2) * (opt + Y * Y + freq**2) / opt
                        assert lhs >= D * D + minimum + 2 * freq**2
                        assert (lhs == D * D + minimum) == (freq == 0)
                        count += 1
    assert exceptional
    d = Q(1, 6)
    ratio = (2 + 3 * d**2) * (3 + 2 * d**2) / (25 * d**2 * 9)
    assert ratio == Q(55, 54)
    print(
        "sector-frequency tests",
        count,
        "| exceptional minima",
        exceptional,
        "| 5D amplitude threshold",
        ratio,
    )


def target_checks():
    # Exact enclosure of d_2 from the defining polynomial.
    lo, hi = Q(16829, 100000), Q(16830, 100000)

    def poly(d):
        return 3 * d**4 - 106 * d * d + 3

    assert poly(lo) > 0 > poly(hi)
    upper = 7 + (2 + 3 * hi**2) / (3 + 2 * lo**2) * (2 * hi**2 + 3 / lo**2) / 5
    assert upper < Q(43, 2)
    assert (16 - 3 * upper / 5) / 7 > Q(31, 70)
    assert Q(2, 5) - Q(4, 25) * 70 / 31 == Q(6, 155)
    # Velocity derivatives of Gamma at the 5D switch.
    for active in (0, 1):
        q = Q(1, 4)
        # E and H have projections 1/2 on the unit C and opposite
        # perpendicular components of squared length 1/8.
        vel_C = Q(5, 2) + Q(active, 2)
        vel_AB = Q(5, 8) + Q(3 * active, 8)
        vel_t = Q(3, 2) + Q(active, 2) + (1 - active) * Q(1, 8)
        assert vel_C - vel_AB - q * vel_t == [Q(47, 32), Q(3, 2)][active]
    # Distinct-sheet cross pairing, computed by integration of the
    # trace modes. The variance bound is worst at aligned frames.
    cnt = 0
    for k in range(2, 22):
        n, j = 2 * k + 1, k + 1
        alpha = Q(j, n)
        for h in (Q(1, 50), Q(1), Q(4), Q(k), Q(17 * k)):
            p = n + h
            q, c = 1 / (p - k), (p - j) / p
            D = h * (p - j) / (p * (p - k))
            E2 = 2 * c * c - D
            assert E2 - c * c == (1 - c) * (1 - q - c) > 0
            assert E2 < 1 and (2 * c - 1 - D + q * (1 - c)) == 0
            mu = 1 + j / h
            # sqrt(uv)/d at contact
            R = 1 + 2 * j * k / (p * h)
            assert (1 + R) / (2 * c) == mu
            assert (R - 1) / (R + 1) == j * k / ((p - j) * (p - k))
            # Bracket the d in (76) by squaring its exact identity.
            a, b = Q(0), Q(1)
            for _ in range(40):
                z = (a + b) / 2
                if (k + j * z * z) * (j + k * z * z) > (n * z * R) ** 2:
                    a = z
                else:
                    b = z
            assert h * (1 - b * b) > n * b * b
            ratio = (k + j * b * b) / (j + k * b * b)
            assert ratio < (h + k) / (h + j)
            V = mu * mu * (1 + ratio * (R - 1) / (R + 1))
            coef = (mu * mu - alpha * V) * h / (h + 2 * j)
            assert coef > 1 - alpha
            for z, delta in product([Q(0), Q(1, 3), Q(3, 4), Q(1)], [Q(0), Q(1, 7), Q(1)]):
                cross = (1 - alpha) * (1 - (1 + delta) * z * mu * h / (h + j)) + delta * z * z * (
                    mu * mu - alpha * V
                ) * h / (h + 2 * j)
                diag = (1 - alpha) * (1 - 2 * z) + coef * z * z
                assert diag > 0 and cross >= 0
                assert cross == (1 - delta) * (1 - alpha) * (1 - z) + delta * diag
                cnt += 1
            for w in [Q(1), 1 + (1 - c) / (2 * (c + Q(1, k))), 1 + (1 - c) / (c + Q(1, k))]:
                t = w * c + (w - 1) / k
                C = w * 2 * c + (w - 1) / k
                AB = w * w * D + w * (w - 1) * c / k
                gamma = C - 1 - AB + q * (1 - t)
                assert gamma == (1 - t) * (w * c + q - 1) + w * w * (1 - c) * (1 - q - c)
                assert gamma == 0 if w == 1 else gamma > 0
    # Fixed-exponent test with the optimizing scalar at the tested exponent.
    p, h = Q(601, 100), Q(101, 100)
    c0 = 2 * p / ((p - 3) * (p - 2)) - 1 / h
    assert c0 == Q(70100, 12190801)
    assert Q(9677, 10**7) < c0 * lo < c0 * hi < Q(9678, 10**7)
    mu = 2 * p / (p - 3)
    V = mu**2 * (1 + (2 + 3 * hi**2) / (3 + 2 * lo**2) / 2)
    A = (mu**2 - Q(3, 5) * V) * h / (h + 6)
    L = Q(2, 5) * mu * h / (h + 3)
    assert A > 0 and Q(2, 5) - L**2 / A > Q(39, 1000)
    assert Q(2, 5) - L == -Q(1402, 603505)
    print("p=6.01 | scalar excess coefficient", c0, "| extreme cross limit", Q(2, 5) - L)
    print(
        "target-coordinate tests", cnt, "| 5D trace margin >= 6/155 | switching velocities passed"
    )


# Polynomial identities and finite tests for the main estimates.


class Polynomial(dict):
    """Sparse Q-polynomials. A monomial is its sorted string of letters."""

    def __init__(self, data):
        if isinstance(data, str):
            assert len(data) == 1
            data = {data: 1}
        elif isinstance(data, (int, Q)):
            data = {"": data}
        super().__init__((key, Q(c)) for key, c in data.items() if c)

    def __add__(self, other):
        out = dict(self)
        for key, c in Polynomial(other).items():
            out[key] = out.get(key, 0) + c
        return Polynomial(out)

    __radd__ = __add__

    def __neg__(self):
        return Polynomial({k: -v for k, v in self.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        out = {}
        for l, a in self.items():
            for r, b in Polynomial(other).items():
                key = "".join(sorted(l + r))
                out[key] = out.get(key, 0) + a * b
        return Polynomial(out)

    __rmul__ = __mul__

    def __pow__(self, m):
        assert isinstance(m, int) and m >= 0
        return prod([self] * m, start=Polynomial(1))

    def positive_coefficients(self, degree):
        assert set(self) == {"t" * i for i in range(degree + 1)}
        v = [self["t" * i] for i in range(degree, -1, -1)]
        assert min(v) > 0
        return v


def tail_kernels():
    """Clear the denominators of pR(z) in the critical-tail argument."""
    a, k, A = map(Polynomial, "akA")
    j, n = k + 1, 2 * k + 1
    # The five exponentials in 2p K(w), after factoring out exp(-p w).
    powers = [n, j, k, 1, 0]
    coeffs = [2 - A, 2 * A - 2, -2, -A, 2]
    assert sum(coeffs) == Polynomial(0)
    two_p_num = sum(
        c * prod([a - t for l, t in enumerate(powers) if i != l], start=Polynomial(1))
        for i, c in enumerate(coeffs)
    )
    assert two_p_num == 2 * k * (j * (2 * a - n) * (a - 1) - A * k * a * (a - k))
    # Here a represents z+h, with d=h/(n+h) and m(1+b)=bn.
    for m, b, n in [(2, 2, 3), (k, 1, 2 * k)]:
        assert Polynomial(m * (1 + b)) == Polynomial(b * n)
        one_scale = (a + m) * (a + n) - (1 + b) * a * (a + n) + b * a * (a + m)
        assert one_scale == Polynomial(m * n)

    # Even-dimensional critical energy. With p=h+2k and n=2k,
    # c(1/h - 2/(h+k) + 1/p) = 1 and c k/[h(h+k)] = p/n.
    h = Polynomial("h")
    p, n = h + 2 * k, 2 * k
    assert (h + k) * p - 2 * h * p + h * (h + k) == n * k
    D = Polynomial("D")
    # H_D(1) = k(D-h/p)/[h(h+k)].
    assert D * (h + k) * p - (D + 1) * h * p + h * (h + k) == k * (p * D - h)

    # The quadratic reserve for near equality, in hundredths for the four comparisons.
    assert Q(1, 250) * Q(1, 2) / 2 == Q(1, 1000)
    assert Q(1, 200) >= 4 * Q(1, 1000)
    assert (Q(-3, 100) + Q(11, 500)) / 2 == -Q(1, 250)
    for cost, loss in zip((29, 38, 34, 30), (30, 39, 35, 45)):
        assert 250 * cost < 249 * loss

    # Endpoints of the concave lower bounds for (38).
    for v in [Q(0), Q(1)]:
        q = Q("2.5") + Q("1.875") * v + Q(".2") * v**2
        assert Q(".78") - Q(".30") * v - Q("1.5") / q > Q(".152")
    assert Q("5.66") ** 2 > 32
    assert -Q(8, 35) + Q(18, 35) / Q("5.66") > -Q(".138")
    for v in [Q(".4"), Q(1)]:
        assert Q(".62") + (1 + v) / 7 - v / 3 - 4 / (3 * (2 + v)) > Q(".126")
    assert Q(6, 49) * Q("1.26") * Q(3, 4) < Q(".116")
    print("critical tail transforms | energy normalization | rigidity reserve | scalar bounds passed")


def symbolic_core():
    """Check identities as polynomials after clearing the displayed denominators."""
    k, p, e, A, B, x, y, s, u, v, R = map(Polynomial, "kpeABxysuvR")
    j, n = k + 1, 2 * k + 1
    h = p - n
    # (15). Multiply the c_l by k^2.
    c, f = k * k - 1, j
    assert c + f == k * j and c + 1 == k * k and c == (k - 1) * f
    an, ad = j * (p - 1), k * p * (p - k)
    assert c * p + f * (p - k) == k * an
    assert 2 * k * (p - k) - j * (p - 1) == (k - 1) * h
    # (17) -> (18), after moving the past onto the other slot.
    # L,M,N denote Q(Y,Z), Q(Z,Z), Q(Y,Y). H terms cancel unchanged.
    L, M, N = map(Polynomial, "LMN")
    assert (
        2 * (1 + B - A) * (L - N) - A * (M - 2 * L + N) - 2 * B * (L - N)
        == 2 * L - (2 - A) * N - A * M
    )
    # (24), after symmetrizing. C,E,F are the three integrated K pairings
    # of chi Z and chi Y. Integrals use the s*dmu measure.
    C, E, F = map(Polynomial, "CEF")
    assert (
        2 * (1 + B - A) * (L - N) - A * (M - 2 * L + N) + C - 2 * E + F
        == 2 * (1 + B) * L - 2 * E + C - A * M - (2 + 2 * B - A) * N + F
    )
    # (26)–(28). Mean and transverse components on the one-defect model.
    ta, tb, tq = j + k * e, k + j * e, 2 * k + e  # means times n

    def polar(a, b, c, d):
        return e * a * c + k * (a * d + b * c)  # Q times n

    assert polar(1, e, u, v) == j * e * u + k * v
    assert polar(1, 1, 1, 1) == tq
    assert n * (j * e**2 + k) - tb**2 == k * j * (1 - e) ** 2
    vec = x * (j * u + k * e * v) + y * (j * e * u + k * v) + R * polar(1, 1, u, v)
    mean = x * ta + y * tb + R * tq
    trans = n * (j * e * u + k * v) - tb * (j * u + k * v)
    assert j * (n * vec - mean * (j * u + k * v)) == (j * (y - x) + R) * trans
    # (30), (31). x=s^k. First two expressions are multiplied by k^2.
    row = j * (x - s) - f * (1 - s)
    free = c * x + 1
    assert row == j * (x - 1) and j * free + row == k * k * j * x
    assert j * (c * (s * x - x) + (s * x - 1)) - row == k * k * j * x * (s - 1)
    # (35). Clear 2 ad n p(p-k)(p-j)(p-1)h.
    val = (
        -2 * ad * n * (p - k) * (p - j) * (p - 1) * h
        + 2 * ad * p * ta * (p - j) * (p - 1) * h
        + 2 * (ad - an) * p * tb * (p - k) * (p - 1) * h
        + an * p * tq * (p - k) * (p - j) * h
        - (2 * ad - an) * e * n * p * (p - k) * (p - j) * (p - 1)
    )
    assert val == -4 * ad * k * j * (e * p - h) * (p - j) * (p - 1)
    assert n * p - k * n == j * p + k * h and n * p - j * n == k * p + j * h
    assert n * p - n == 2 * k * p + h
    # (36)–(39), including the local term on positive free times.
    pair = polar(1 - x, 1 - e * x, 1 - y, 1 - e * y)
    assert pair == k * (1 - e) * (2 - x - y) + n * e * (1 - x) * (1 - y)
    klam = (k * (1 + e) + 1) * x - 1
    assert j * k * k * x * (j * u + k * e * v) + j * free * (j * e * u + k * v) + j * row * polar(
        1, 1, u, v
    ) == j * k * klam * (j * u + k * v)
    cost = (
        2 * klam * (n - x * ta)
        - 2 * k * n
        + 2 * k * x * x * (j + k * e * e)
        + k * A * s * polar(1 - x, 1 - e * x, 1 - x, 1 - e * x)
    )
    assert cost == (x - 1) * (
        2 * j * n - 2 * (k * n * e + ta) * x + A * s * k * (n * e * (x - 1) - 2 * k * (1 - e))
    )
    G = -2 * n + 2 * x * ta + 2 * (1 - A) * s * x * tb + A * s * tq - (2 - A) * s * x * x * n * e
    assert G == -n * (1 - x) * (2 - e * s * ((2 - A) * x + A)) + 2 * k * (1 - e) * (
        -x + s * (A + (1 - A) * x)
    )
    # (46),(47). S is the start, X=S^k, x=u^k at relative scale u.
    S, X = map(Polynomial, "SX")
    assert S * X * free + S * (x - 1) - k * k * X * x == k * k * (S - 1) * X * x - S * (X - 1) * (
        x - 1
    )
    assert (
        -2 + 2 * X + 2 * (1 - A) * S * X + A * S - (2 - A) * S * X * X
        == -2 * (X - 1) * (S * X - 1) + A * S * (X - 1) ** 2
    )
    # (53): after subtraction of j/n and multiplying by nk(2k+jv).
    assert (n * k + (1 + v) * k - n * v - j * k) * (2 * k + j * v) - 2 * j * k * k == j * v * (
        j * k - 2 * k - j * v
    )
    # (11): the two critical initial integrals vanish at z=1 and
    # their normalized derivatives have the sign of z^(n-m)-1.
    for dim, m, b in [(2 * k, k, 1), (3, 2, 2)]:
        g = p - dim
        assert (1 + b) * (g + m) == b * p + g
        assert (b * p + g) * m == b * dim * (g + m)
    print(
        "polynomial identities | kernel, active-set expansion, transverse term, "
        "scalar step, return cost, translated cutoff and endpoint profiles passed"
    )


def polynomial_certificates():
    # Direct multiplication, independent of the interpolation in late().
    t = Polynomial("t")
    k = t + 3
    j, n = k + 1, 2 * k + 1
    x = Q(9, 10)
    expected = [
        [1552, 12627, 30733, 19728],
        [335104, 5383008, 34233961, 107735294, 169089801, 112624048, 16088384],
        [2328, 21283, 63467, 61332],
        [3086784, 52826448, 366731641, 1311078514, 2512416001, 2389932888, 838615824],
    ]
    for i in (1, 2):
        # L multiplied by n^2*j, V by (n^2*j)^2.
        inv = Q(5, 4) if i == 1 else Q(5, 3)
        L = (
            Q(97, 100) * n * n * j
            - n * j * (1 / inv + 3 - i)
            - inv * k * (n + x * x * j * Q(1, i))
        )
        if i == 1:
            L = L - 2 * k * j
            V = n * (
                j * (n * j * x - 2 * (inv * x * k + k + j)) ** 2 + k * (n * j * x - 4 * j) ** 2
            )
        else:
            V = Q(1, 2) * x * x * n * (j * (n * j - 2 * k * inv) ** 2 + (k - 1) * n * n * j * j)
        for power, poly in enumerate((L, L**2 - V), start=1):
            row = poly.positive_coefficients(3 * power)
            assert [c * (200 * (i + 1)) ** power for c in row] == expected[2 * (i - 1) + power - 1]
    for k, lo, hi, a, b in [(2, Q(57, 50), Q(71, 50), 2, 5), (3, Q(7, 5), Q(2), 1, 2)]:
        # z=Z/T, x=X/U, d=D/Y. Compute L_k*U*Y^2 literally.
        Z, T = lo + hi * t, 1 + t
        X, U, Y, D = Z**a, T**a, Z**b, T**b
        r = Y - D
        L = U * Y**2 - D * X * Y + Q(1, k) * (U - X) * Y**2 + Q(1, 2 * k + 1) * r * X * Y
        if k == 2:
            L -= Q(21, 50) * r * Y * U + Q(4, 7) * r * (Q(2, 5) * r * U - Q(1, 2) * D * (X - U))
        else:
            L -= Q(19, 50) * r * Y * U + Q(6, 49) * Q(63, 50) * r * r * U
        assert len(L.positive_coefficients(2 * b + a)) == 2 * b + a + 1
    print("direct coefficient check | all 4 printed early rows and 19 late coefficients positive")


def spatial_cancellation():
    # Equation (14) tested on individual zero-sum triples of frequencies.
    # Each k-form is a frequency wedged with an arbitrary coordinate
    # (k-1)-form. Compute the P-column contraction without choosing a
    # diagonal frame. A nonclosed perturbation must be detected too.
    def wedge(vec, basis):
        return {
            tuple(sorted((i,) + basis)): a * (-1) ** sum(b < i for b in basis)
            for i, a in enumerate(vec)
            if i not in basis and a
        }

    def contraction(left, right, grad):
        out = 0
        universe = set(range(len(grad)))
        for I, a in left.items():
            for J, b in right.items():
                if set(I) & set(J):
                    continue
                (z,) = universe.difference(I, J)
                parity = sum(i > j for i, j in combinations(I + J + (z,), 2))
                out += (-1) ** parity * a * b * grad[z]
        return out

    count = detected = 0
    for k in (2, 3, 4):
        n = 2 * k + 1
        for start, step in product(range(n), (1, 2)):
            order = tuple((start + i * step) % n for i in range(n))
            L = tuple(sorted(order[: k - 1]))
            R = tuple(sorted(order[k - 1 : 2 * k - 2]))
            for a, b in product((1, 2, 3), (-1, 2)):
                xi = tuple((a + i) ** 2 for i in range(n))
                eta = tuple((i + b) ** 3 for i in range(n))
                w = tuple(-x - y for x, y in zip(xi, eta))
                U, V = wedge(xi, L), wedge(eta, R)
                assert contraction(U, V, w) == contraction(V, U, w) == 0
                # Keep frequencies but change the gradient coefficient.
                ell = order[-1]
                other = tuple(z + (i == ell) for i, z in enumerate(w))
                r, s = order[-3:-1]
                val = contraction(U, V, other)
                assert abs(val) == abs(xi[r] * eta[s] - xi[s] * eta[r])
                count += 1
                detected += bool(val)
    assert detected == count == 252
    print(
        "polarized Fourier tests | closed triples",
        count,
        "| nonzero controls after breaking gradient alignment",
        detected,
    )


def mixed_determinants():
    """Check the two permutation signs and Nj normalization in (12).

    The comparison on the left uses the ordinary determinant of a pencil
    and never constructs a complementary index set. The right-hand side
    uses the raw k-minors and the two alternating signs of (61).
    """

    def determinant_coefficient(matrices, a, b):
        # Build the ordinary determinant one row at a time, tracking
        # the powers of the two indeterminates. Each mask records the
        # columns used so far. A single input matrix gives a scalar minor.
        dim = len(matrices[0])
        table = {(0, 0, 0): 1}
        for i in range(dim):
            nxt = {}
            for (mask, u, v), val in table.items():
                for l in range(dim):
                    bit = 1 << l
                    if mask & bit:
                        continue
                    signed = val * (-1) ** bin(mask >> (l + 1)).count("1")
                    for t, mat in enumerate(matrices):
                        r, s = u + (t == 1), v + (t == 2)
                        if r > a or s > b:
                            continue
                        key = (mask | bit, r, s)
                        nxt[key] = nxt.get(key, 0) + signed * mat[i][l]
            table = nxt
        return table.get(((1 << dim) - 1, a, b), 0)

    pencils = vertices = 0
    for k in (2, 3, 4):
        n = 2 * k + 1
        indices = tuple(range(n))
        sets = list(combinations(indices, k))
        N = len(sets)
        Nj = N * (k + 1)

        def compound(M):
            return [
                [determinant_coefficient(([[M[i][h] for h in H] for i in I],), 0, 0) for H in sets]
                for I in sets
            ]

        partitions = []
        for u, I in enumerate(sets):
            for i in indices:
                if i in I:
                    continue
                J = tuple(h for h in indices if h != i and h not in I)
                sign = (-1) ** sum(a > b for a, b in combinations(I + J + (i,), 2))
                partitions.append((u, sets.index(J), i, sign))
        assert len(partitions) == Nj

        def pairing(P, U, V):
            return sum(
                c * d * P[i][l] * U[u][w] * V[v][z]
                for u, v, i, c in partitions
                for w, z, l, d in partitions
            )

        def dense(r):
            return [
                [(i + 1) * (l + 2) % (r + 3) - r + ((i + r) % n == l) * (n + 5) for l in indices]
                for i in indices
            ]

        P, L, R = map(dense, (1, 2, 3))
        U, V = compound(L), compound(R)
        for M in (P, P[::-1], P[:-1] + [P[0]]):
            left = determinant_coefficient((M, L, R), k, k)
            assert left != 0 and pairing(M, U, V) == left
            B = compound(M)
            det = determinant_coefficient((M,), 0, 0)
            assert pairing(M, B, B) == Nj * det
            pencils += 1

        # At each diagonal rank, compute absolute row sums of the
        # square of the unsigned adjacency matrix j|Q|. All binary
        # patterns of a given rank are equivalent by permutation.
        masks = [sum(1 << i for i in I) for I in sets]
        for rank in range(n + 1):
            keep = (1 << rank) - 1
            peak = 0
            for I in masks:
                for H in masks:
                    # An edge with leftover index i goes to the two
                    # complements of I union {i}, H union {i}.
                    row = sum(
                        bin(keep & ((I & H) | (1 << i))).count("1")
                        for i in range(rank)
                        if not (I | H) & (1 << i)
                    )
                    peak = max(peak, row)
            bound = (k + 1) ** 2 if rank == n else k * (k + 1)
            assert peak <= bound
            if rank >= n - 1:
                assert peak == bound
            vertices += 1
    print("mixed determinant pencils", pencils, "| squared row-sum tests", vertices)


def cutoff_examples():
    """Two critical five-dimensional starts at which a blanket cap fails."""

    def reference(sig, p, r, inv_power):
        # Free up to r, then I. Both means are computed from the full list.
        D = prod(sig)
        assert D == (p - 5) / p and inv_power**p.denominator * r**p.numerator == 1
        a, b = (sum(prod(c) for c in combinations(sig, m)) / 10 for m in (2, 3))
        q = sum(sig) / 5  # Q(I,I)
        A = 3 * (p - 1) / (2 * p * (p - 2))
        step = (
            -1 / p
            + r**2 * a / (p - 2)
            + (1 - A) * r**3 * b / (p - 3)
            + A * r * q / (2 * (p - 1))
            - (1 - A / 2) * r**5 * D / (p - 5)
        )
        return step * inv_power

    one = Q(1)
    sig = (one,) * 4 + (Q(1, 6),)
    a2 = sum(prod(c) ** 2 for c in combinations(sig, 2)) / 10
    S = Q(6, 5)
    assert a2 * S**4 == Q(792, 625) > 1 and S**5 * prod(sig) == Q(1296, 3125) < 1
    J = reference(sig, Q(6), S, S**-6)
    assert 6 * S**6 * J == -Q(14201, 50000) and J == -Q(71005, 4478976)

    sig = (one,) + (Q(1, 2),) * 3 + (Q(8, 21),)
    a2 = sum(prod(c) ** 2 for c in combinations(sig, 2)) / 10
    S, r = Q(11, 10) ** 4, Q(9, 8) ** 4
    assert 2 < S**2 < r**2 and a2 == Q(1201, 10080) and a2 * r**4 < 1
    J = reference(sig, Q(21, 4), r, Q(8, 9) ** 21)
    assert -Q(113, 1000) < J < -Q(112, 1000) < -Q(10, 11) / 42
    print("critical starts | over-cap prescribed past and free interval beyond x=2 passed")


def portable_bounds():
    # Full-rank envelope in §5.1, rebuilt before expanding in z.
    for s, A, t, peak in (
        (Q(19, 20), Q(2, 5), Q(7, 20), Q(1493, 70000)),
        (Q(1), Q(2, 7), Q(7, 20), Q(83, 4900)),
        (Q(1), Q(1, 5), Q(1, 5), -Q(1, 250)),
    ):
        a = A * s
        b = 1 + s - a / t
        c = -s + a / 2 * (1 + 1 / t)
        assert b > 0 and 4 * a * c + b * b > 0 and b + Q(9, 5) * c > 0
        for x in [Q(41, 50), Q(9, 10)]:
            z = min(1, x * b / (2 * a))
            f = -1 + (1 + s) * x * z - (1 - A / 2) * s * x * x - a / 2 * (2 * z * z - 1)
            f += a / 2 * (t + (1 + x * x - 2 * x * z) / t)
            assert f < 0 if x == Q(41, 50) else f == peak < Q(11, 500)
    # The two isolated deficient ranks at k=2. Clear the radicals only
    # after proving the right hand side positive.
    x, a, q, c = Q(9, 10), Q(19, 50), Q(2, 3), Q(817, 1000)
    assert c * c > q
    L = Q(97, 100) - a / 2 * (Q(4, 5) + q * (1 + x * x * Q(3, 5)) * Q(5, 4) + Q(4, 5) + 2 * c)
    V = (
        Q(3, 5) * (x - a * (x * q * Q(5, 4) + q + c)) ** 2
        + Q(2, 5) * (x * Q(19, 20) - a * (1 + c)) ** 2
    )
    assert (L, L * L - V) == (Q(36077, 300000), Q(37062497, 18000000000))
    L = Q(97, 100) - a / 2 * (Q(3, 5) + q * (1 + x * x * Q(3, 10)) * Q(5, 3) + c)
    V = x * x / 10 * (3 * (1 - a * q * Q(5, 3)) ** 2 + Q(19, 20) ** 2)
    assert (L, L * L - V) == (Q(394523, 900000), Q(30728172529, 810000000000))

    # One-sided logarithm bounds are sufficient for (29) and (52).
    def log_interval(x):
        z = (x - 1) / (x + 1)
        assert 0 <= z < 1
        total = sum(2 * z ** (2 * i + 1) / (2 * i + 1) for i in range(12))
        return total, total + 2 * z**25 / (25 * (1 - z * z))

    def H(a, b):
        return (
            (b - a) + Q(4, 9) * log_interval((b - 1) / (a - 1))[1] - log_interval(b / a)[0] / 9
        ) / 2

    assert H(Q(6, 5), Q(3, 2)) < Q(342, 1000)
    assert H(Q(3, 2), Q(2)) < Q(389, 1000)
    assert log_interval(Q(2))[0] > Q(69, 100)
    assert log_interval(Q(5, 2))[1] < Q(92, 100)
    assert log_interval(Q(5))[1] < Q(161, 100)
    for high in (False, True):
        slope = Q(3, 2) if high else Q(7, 6)
        two = Q(82, 100) * Q(13, 15) ** 2 * slope + Q(108, 100) * Q(342, 1000)
        if not high:
            two += Q(14, 10) * Q(389, 1000)
        assert Q(24, 106) * two < Q(30 if high else 38, 100)
        for k, x0 in ((3, Q(1)), (4, Q(6, 5))):
            length, log = (Q(3, 10), Q(92, 100)) if high else (Q(4, 5), Q(161, 100))
            mass = (length + log * (Q(9, 16) if k == 3 else 1)) / k
            bound = Q(3, 4) * x0 * x0 * slope * 2 / k + Q(11, 10) * mass
            assert bound / 4 < Q(30 if high else 34, 100)
    assert Q(101, 100) ** 2 / 4 < Q(29, 100)
    assert Q(11, 500) * Q(4, 41) * Q(50, 41) ** 5 < Q(3, 500) < Q(1, 100)
    print("portable arithmetic | full and deficient ranks, angular costs passed")


# Two projection histories, interval bounds and switching tests.


def history_params(k, h):
    j, n = k + 1, 2 * k + 1
    p = n + h
    d = h / p
    b = 1 / (k * p - 1)
    rho = b * (p - 1) / (p - j)
    C = k * (p - k) * b
    F = b * j * (p - 1) / (2 * p)
    return j, n, p, d, b, rho, C, F


def polarized():
    # Increasing wedges, normalized by using averages on raw compound matrices.
    # Sparse tuples permit testing off-diagonal entries and their signs.
    def orient(I, J, l):
        return (-1) ** sum(a > b for a, b in combinations(I + J + (l,), 2))

    count = 0
    for k in (2, 3, 4):
        j, n = k + 1, 2 * k + 1
        sets = list(combinations(range(n), k))
        allset = set(range(n))
        N = len(sets)
        for s in [(Q(1),) * (n - 1) + (Q(1, 7),), tuple(Q(i + 1, n) for i in range(n))]:
            a = {I: prod(s[i] for i in I) for I in sets}
            b = {I: prod(s[i] for i in allset.difference(I)) for I in sets}

            def polar(U, V):
                t = 0
                for (I, H), u in U.items():
                    for l in allset.difference(I, H):
                        J = tuple(sorted(allset.difference(I, (l,))))
                        L = tuple(sorted(allset.difference(H, (l,))))
                        t += s[l] * orient(I, J, l) * orient(H, L, l) * u * V.get((J, L), 0)
                return t / (j * N)

            A = {(I, I): v for I, v in a.items()}
            assert polar(A, A) == prod(s)
            for seed in range(5):
                U = {
                    (I, H): Q((i * 7 - m * 3 + seed) % 11 - 5, 4)
                    for i, I in enumerate(sets)
                    for m, H in enumerate(sets)
                    if i == m or (i * 5 + m * 3 + seed) % 13 == 0
                }
                assert polar(A, U) == polar(U, A) == sum(U[I, I] * b[I] for I in sets) / N
                assert (
                    j * polar(U, U)
                    <= (
                        j * sum(x * x for x in U.values())
                        - sum((1 - b[I]) * U[I, I] ** 2 for I in sets)
                    )
                    / N
                )
                count += 1
    return count


def certificates():
    # Coefficients indexed by ascending powers of X=k-2. Verify each
    # degree-five identity by evaluation at seven distinct integers.
    rows = [
        [216, 936, 1200, 664, 168, 16],
        [416, 1896, 2422, 1332, 336, 32],
        [1224, 3768, 4192, 2152, 520, 48],
        [1584, 5832, 6870, 3596, 872, 80],
    ]
    for (r, e), row in zip(product((1, 3), (0, 1)), rows):
        for X in range(7):
            k = X + 2
            j = k + 1
            n = 2 * k + 1
            h = e * n
            p = n + h
            z = (
                8 * j * (r * (2 * k**3 * (p - k) - (k * p - 1) * j) - j * k * k)
                - 2 * k * k * h * (r * k + j) ** 2
            )
            assert z == sum(a * X**i for i, a in enumerate(row)) > 0
    assert Q(3, 8) + Q(1, 4) / (8 * Q(11, 30)) + Q(1, 30) < Q(1, 2)
    assert (Q(1, 2) + Q(2, 9)) ** 2 / (8 * Q(2, 5)) < Q(1, 2)


def model(k, h, x):
    j, n, p, d, b, r, C, F = history_params(k, h)
    y, z = x**k, x**j
    H = 1 + r * j / 2
    # Integrated active control I from a switch at t=xg.
    ta = 1 - k / p
    tb = 1 - j / p
    tu = 1 - 1 / p
    assert C == (1 + b) * ta == tb + 2 * F
    assert H * (p - j) / p == tb + F
    assert C - F >= Q(1, 2) and r <= Q(2, 9) and b * j / (2 * n) <= Q(1, 30)
    raw = (z * ta + y * tb - y * z / j) / (p - j) - k * y * z / (j * p)
    raw += r * ((z * ta + j * y * y * tu / 2 + (k - 1) * y * z) / (p - 1) - k * y * z / p)
    sub = (p - j) * (raw - H / p)
    loss = (y - 1) * (C * (z - 1) - F * (y - 1))
    assert sub == -loss and loss >= (y - 1) * (z - 1) / 2
    # The two separate derivatives, computed at a fresh switch.
    slopej = (j * ta + k * tb - Q(n, j)) / (p - j) - k * n / (j * p)
    slope1 = (j * ta + j * k * tu + (k - 1) * n) / (p - 1) - k * n / p
    assert slopej == -k / (p * (p - j)) and slope1 == k * (k * p - 1) / (p * (p - 1))
    assert slopej + r * slope1 == 0
    # Saturated arc variance and angular error constants.
    m = Q(1, k)
    L = m * min(1, z)
    E = m * (z - min(1, z)) ** 2 / (2 * z)
    assert E * y <= Q(3, 8) * (y - 1) * (z - 1)
    for v in (Q(0), Q(1, 2), Q(1)):
        A = x * (1 + r * v)
        H0 = r * v * min(max(2, x), y)
        M = A * ta + tb - L - H0 * (1 - tb)
        if x == 1:
            assert M == 1 + d + r * v * d - L == A + d - L - H0 * (1 - d) == A * d + 1 - L
            assert (A * d + d - L) ** 2 < min((A + d - L) ** 2, (A * d + 1 - L) ** 2)
        assert M >= (Q(11, 30) if x >= 1 else Q(2, 5))
        if x >= 1:
            assert 4 * y * (A - 1 - H0) ** 2 <= (y - 1) * (z - 1)
        else:
            assert 4 * y * (1 - x) ** 2 <= (1 - y) ** 2
            assert y * (A - 1 - H0) ** 2 <= (Q(1, 2) + Q(2, 9)) ** 2 * (y - 1) * (z - 1)
        extra = b * j / (2 * n) * y * max(y - 2, 0)
        assert y * E + y * (A - 1 - H0) ** 2 / (8 * M) + extra <= loss
    assert 1 / (p - j) + r * (k - 1) / (p - 1) < 1
    # Other endpoint of the affine interpolation.
    a = 1 + b
    f = b * j / 2
    raw1 = a * z + y + f * y * y - C * y * z - H * (p - j) / h
    gap = 2 * j * k * k * b / h
    assert raw1 + y * E < 0
    if x > 1:
        w = y - 1
        t = (z - 1) / w
        assert raw1 == -gap + (t * (a - C) + 1 - C + 2 * f) * w - (C * t - f) * w * w
        assert a - C == k * k * b and 1 - C + 2 * f == k * j * b
        assert 4 * (C - Q(j, 2 * k * k)) > a - C
        if w <= 4:
            assert 1 <= t <= 3
    # Free resolvent and early mass bound.
    c = 1 / (1 + r)
    R = 1 - c
    ell = 1 + k * R
    gamma = 1 - k * R
    beta = k * k * c * R
    assert 0 < gamma < 1 and 1 < ell < k
    assert (gamma + beta / (p - ell)) / (p - k) <= 1 / (p - k) <= Q(1, 3)
    nu = max(Q(n), p - 1)
    assert k < nu < p and j < p
    for t in [Q(2 * k + 1), nu, p, p + 1]:
        assert (gamma + beta / (t - ell)) / (t - k) <= Q(1, 3)
        K = -c / (t - j) + R * (k - 1) / (t - 1)
        assert -K / (1 - K) == (gamma + beta / (t - ell)) / (t - k)
    # Check the state bound at a delayed switch from a single pulse.
    for scale in ([Q(2), Q(3)] if ell.denominator < 100 else []):
        L = ell.denominator
        t = scale**L
        pulse = (t**k - scale ** int(L * ell)) / (k - ell)
        assert 0 <= pulse <= t**k / (k - ell)
        assert (gamma * t**k + beta * pulse) <= t**k * (gamma + beta / (k - ell))


def triangle():
    count = 0
    for k in (2, 3, 4, 6):
        for h in (Q(1, 20), Q(1), Q(101, 100), Q(2 * k + 1)):
            j, n, p, d, b, r, C, F = history_params(k, h)
            for x in (Q(1, 2), Q(1), Q(101, 100), Q(9, 5)):
                y, z = x**k, x**j
                L = min(Q(1), z) / k
                for v in [Q(1, 7), Q(1)]:
                    A = x * (1 + r * v)
                    H = r * v * min(max(2, x), y)
                    for split in range(1, 5):
                        ss = [Q(9, 10)] * split + [Q(1)] * (n - split)
                        D = prod(ss)
                        assert D >= d
                        vals = Counter(prod(q) for q in combinations(ss, k))
                        N = comb(n, k)
                        assert sum(a * v0 for a, v0 in vals.items()) / N <= (j + k * D) / n
                        assert sum(D * v0 / a for a, v0 in vals.items()) / N <= (k + j * D) / n
                        for t in (Q(1, 8), Q(1), Q(3)):

                            def dual(a, b):
                                return (A * a + b - L) ** 2 / (t + H * (1 - b))

                            assert dual(D, D) <= min(dual(1, D), dual(D, 1))
                            assert (
                                sum(dual(a, D / a) * v0 for a, v0 in vals.items()) / N
                                <= (j * dual(1, D) + k * dual(D, 1)) / n
                            )
                            count += 1
    return count


def excursions():
    # At k=2, h=1 the two free exponents are 2 and 24/19. Use ratios
    # which are nineteenth powers to integrate entire arcs over Q.
    k, h = 2, Q(1)
    j, n, p, d, b, r, C, F = history_params(k, h)
    ell = 1 + k * r / (1 + r)
    assert ell == Q(24, 19)
    e = (Q(1), Q(1))

    def plus(a, b):
        return tuple(x + y for x, y in zip(a, b))

    def mul(t, a):
        return tuple(t * x for x in a)

    def dot(a, b):
        return (3 * a[0] * b[0] + 2 * a[1] * b[1]) / 5

    def run_arc(D, x, w, t):
        def polar(a, b):
            return (D * a[0] * b[0] + 2 * a[0] * b[1] + 2 * a[1] * b[0]) / 5

        a, b = (Q(1), D), (D, Q(1))
        assert polar(a, e) == dot(b, e) and polar(a, a) == D
        H = 1 + r * j / 2

        def mean(U, V):
            return mul(1 / (1 + r), plus(U, mul(r, V)))

        def act(U, V, s):
            # Integral from current time to infinity, permanently active.
            return (
                (dot(e, U) + s**j * dot(b, e) - Q(1, j)) / (p - j)
                - k / (j * p)
                + r * ((dot(e, V) + j * s * polar(e, e) / 2 + k - 1) / (p - 1) - k / p)
            )

        s = 1 / x
        U = V = mul(s**k, a)
        base = act(U, V, s)
        U = plus(mul(w**j, U), mul((1 - w**j) / j, e))
        V = plus(mul(w, V), mul((k - 1) * (w - 1), e))
        s *= w
        prev = act(U, V, s)
        X = mean(U, V)
        delta = mul(k * r / (1 + r) ** 2, plus(U, mul(-1, V)))
        # Free X(L) = A exp(kL) + B exp(ell L).
        B = mul(1 / (ell - k), delta)
        A = plus(X, mul(-1, B))
        W = t**19
        Xend = plus(mul(W**k, A), mul(t**24, B))
        delta = mul(t**24, delta)
        U = plus(Xend, mul((1 + r) / k, delta))
        V = plus(Xend, mul(-(1 + r) / (k * r), delta))
        assert mean(U, V) == Xend
        # Verify admissibility over the whole free interval by triangle.
        assert dot(A, A) * W ** (2 * k) <= Q(9, 10) ** 2
        assert dot(B, B) * t**48 <= Q(1, 10) ** 2

        def integ(power):
            return (1 - t ** (-int(19 * power))) / power

        free = sum(
            s**j * dot(b, J) * integ(p - j - m)
            + r
            * j
            * s
            / 2
            * sum(polar(J, K) * integ(p - 1 - m - l) for K, l in [(A, k), (B, ell)])
            for J, m in [(A, k), (B, ell)]
        )
        tail = act(U, V, s * W) * W ** (-p)
        extra = (free + tail - prev) * w ** (-p)
        margin = base + extra - H * D / (h * x**n)
        assert margin < 0
        if w == 1:
            # No first excursion. Replay one ordinary delayed switch.
            assert delta == (0, 0)
            assert margin == W ** (-p) * (act(U, V, s * W) - H * D * (s * W) ** n / h)
        if t == 1:
            assert extra == 0
        return extra, margin

    positive = boundary = 0
    for D, x, w, t in product(
        (d, Q(17, 100)),
        (Q(1), Q(101, 100), Q(103, 100)),
        (Q(1), Q(201, 200), Q(101, 100)),
        (Q(1), Q(2001, 2000), Q(1001, 1000)),
    ):
        if t == x == 1 and D == d:
            continue
        run_arc(D, x, w, t)
        # Durations are proportional to log(w) and log(t).
        if w > 1 and t > 1:
            positive += 1
        else:
            assert w == 1 or t == 1
            boundary += 1
    count = positive + boundary
    assert (positive, boundary, count) == (24, 27, 51)
    print(
        f"single-return grid | {positive} strictly positive-duration cases "
        f"+ {boundary} boundary checks = {count} grid cases"
    )
    # Re-evaluate a grid point to check its exact gain separately.
    gain, margin = run_arc(Q(17, 100), Q(103, 100), Q(201, 200), Q(1001, 1000))
    assert gain > 0 and gain * 10**6 // 1 == 685 and margin * 10**6 // 1 == -2807
    print(
        "single-return witness | gain and margin in millionths (floors)",
        gain * 10**6 // 1,
        margin * 10**6 // 1,
    )


class Bounds:
    """Closed rational intervals, no conversion to machine reals."""

    def __init__(self, x, y=None):
        self.lo, self.hi = (
            (x.lo, x.hi) if isinstance(x, Bounds) else (Q(x), Q(x if y is None else y))
        )
        assert self.lo <= self.hi

    def __add__(self, b):
        b = Bounds(b)
        return Bounds(self.lo + b.lo, self.hi + b.hi)

    __radd__ = __add__

    def __neg__(self):
        return Bounds(-self.hi, -self.lo)

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return b + (-self)

    def __mul__(self, b):
        b = Bounds(b)
        a = [x * y for x, y in product([self.lo, self.hi], [b.lo, b.hi])]
        return Bounds(min(a), max(a))

    __rmul__ = __mul__

    def __truediv__(self, b):
        assert not isinstance(b, Bounds)
        return self * (1 / Q(b))


def tiny_power(x, a):
    # Binomial series, tail bounded by twice the first omitted term.
    assert 1 <= x <= Q(51, 50) and abs(a) <= 7
    term = total = Q(1)
    for i in range(1, 12):
        term = term * (x - 1) * (a - i + 1) / i
        if i < 11:
            total += term
    return Bounds(total - 2 * abs(term), total + 2 * abs(term))


def fixed_diagnostic():
    k, h = 2, Q(101, 100)
    j, n, p, d, b, r, C, F = history_params(k, h)
    ell = 1 + k * r / (1 + r)
    assert ell == Q(241001, 190901)
    D = Bounds(Q(16829, 100000), Q(16830, 100000))
    assert d < D.lo and 3 * D.lo**4 - 106 * D.lo**2 + 3 > 0 > 3 * D.hi**4 - 106 * D.hi**2 + 3
    s, w, t = Q(100, 103), Q(201, 200), Q(51, 50)
    e = (Q(1), Q(1))
    a, b = (Q(1), D), (D, Q(1))

    def dot(x, y):
        return (3 * x[0] * y[0] + 2 * x[1] * y[1]) / 5

    def polar(x, y):
        return (D * x[0] * y[0] + 2 * x[0] * y[1] + 2 * x[1] * y[0]) / 5

    def combine(u, X, v, Y):
        return tuple(u * i + v * l for i, l in zip(X, Y))

    def tail(U, V, s):
        return (
            (dot(e, U) + s**3 * dot(b, e) - Q(1, 3)) / (p - 3)
            - 2 / (3 * p)
            + r * ((dot(e, V) + 3 * s * polar(e, e) / 2 + 1) / (p - 1) - 2 / p)
        )

    U = V = combine(s**2, a, 0, e)
    I = tail(U, V, s) - (1 + 3 * r / 2) * D * s**5 / h
    U = combine(w**3, U, (1 - w**3) / 3, e)
    V = combine(w, V, w - 1, e)
    s *= w
    old = tail(U, V, s)
    X = combine(1 / (1 + r), U, r / (1 + r), V)
    f = 2 * r / (1 + r) ** 2
    delta = combine(f, U, -f, V)
    B = combine(1 / (ell - k), delta, 0, e)
    A = combine(1, X, -1, B)
    assert (dot(A, A) * t**4).hi < Q(9, 10) ** 2
    assert (dot(B, B) * tiny_power(t, 2 * ell)).hi < Q(1, 10) ** 2

    def integ(a):
        return (1 - tiny_power(t, -a)) / a

    modes = [(A, k), (B, ell)]
    free = sum(
        s**3 * dot(b, J) * integ(p - 3 - m)
        + 3 * r * s / 2 * sum(polar(J, K) * integ(p - 1 - m - l) for K, l in modes)
        for J, m in modes
    )
    X = combine(t**2, A, tiny_power(t, ell), B)
    U = combine(1, X, (1 + r) / 2 * tiny_power(t, ell), delta)
    V = combine(1, X, -(1 + r) / (2 * r) * tiny_power(t, ell), delta)
    gain = tiny_power(w, -p) * (free + tiny_power(t, -p) * tail(U, V, s * t) - old)
    total = I + gain
    assert gain.lo > 0 > total.hi

    def out(v):
        return v.lo * 10**6 // 1, -(-v.hi * 10**6 // 1)

    assert out(gain) == (691, 701) and out(total) == (-547, -523)
    print("p=6.01 | interval gain and excess, millionths", out(gain), out(total))


def turning():
    # Integrate the nonlocal term in (122) exactly for step controls.
    count = 0
    for k, h in product((2, 3, 5), (Q(1, 2), Q(1), Q(2), Q(5))):
        j, n, p, d, b, r, C, F = history_params(k, h)
        l = p - j
        for u, v in product((Q(1, 2), Q(4, 5)), (Q(1, 3), Q(3, 4))):

            def masses(a):
                assert (2 * a).denominator == 1
                seq = [Q(1), u ** int(2 * a), (u * v) ** int(2 * a), Q(0)]
                return [x - y for x, y in zip(seq, seq[1:])]

            mu = masses(l)
            nu = masses(Q(j))
            for z in product([(Q(1), 0), (Q(3, 5), Q(4, 5)), (0, Q(-1))], repeat=3):
                gain = sum(
                    mu[i] * nu[q] * (1 - sum(a * b for a, b in zip(z[i], z[q]))) / j
                    for i in range(3)
                    for q in range(i)
                )
                var = 1 - sum(sum(m * x[i] for m, x in zip(mu, z)) ** 2 for i in range(2))
                assert 0 <= gain <= var / (2 * k)
                count += 1
    print("unit-control variance cases", count)


def words():
    # Finite histories on diagonal singular frames, with sampled
    # unit diagonal controls. The free arc uses a strict sufficient cap.
    # Times are stored as logarithms of positive rational ratios.
    count = 0
    for k, h in ((2, Q(1)), (2, Q(2)), (3, Q(1))):
        j, n, p, d, b0, r, C, F = history_params(k, h)
        ell = 1 + k * r / (1 + r)
        sets = list(combinations(range(n), k))
        N = len(sets)

        def plus(a, b):
            return tuple(u + v for u, v in zip(a, b))

        def mul(t, a):
            return tuple(t * u for u in a)

        def clear(a):
            d = lcm(*(v.denominator for v in a))
            return d, tuple(v.numerator * (d // v.denominator) for v in a)

        def dot(a, b):
            d0, U = clear(a)
            d1, V = clear(b)
            return Q(sum(u * v for u, v in zip(U, V)), N * d0 * d1)

        I = (Q(1),) * N
        ray = tuple(Q(i % 4 - 1) for i in range(N))
        S = plus(I, mul(-2 * dot(I, ray) / dot(ray, ray), ray))
        assert dot(S, S) == 1
        for sig in ((Q(1),) * (n - 1) + (d + Q(1, 100),), (Q(1),) * (n - 2) + (Q(3, 4), Q(2, 3))):
            D = prod(sig)
            assert D > d
            a = tuple(prod(sig[l] for l in J) for J in sets)
            b = tuple(D / q for q in a)
            terms = []
            loc = {J: i for i, J in enumerate(sets)}
            for i, J in enumerate(sets):
                comp = set(range(n)).difference(J)
                for m in comp:
                    terms.append((i, loc[tuple(sorted(comp - {m}))], sig[m]))
            den, num = clear([v for i, l, v in terms])
            ints = [(i, l, w) for (i, l, v), w in zip(terms, num)]

            def QP(U, V):
                d0, Y = clear(U)
                d1, Z = clear(V)
                return Q(sum(Y[i] * Z[l] * w for i, l, w in ints), N * j * d0 * d1 * den)

            assert QP(a, a) == D and QP(a, S) == dot(b, S)

            def value(s, arcs, last):
                U = V = mul(s**k, a)
                cost = -(1 + j * r / 2) * D * s**n / h
                disc = Q(1)
                for Z, root in arcs + [(last, None)]:
                    # For finite arcs length is ell.denominator * log(root).
                    def power(q):
                        e = q * ell.denominator
                        assert Q(e).denominator == 1
                        return root ** int(e)

                    def integ(q):
                        assert q > 0
                        return 1 / q if root is None else (1 - power(-q)) / q

                    if Z is None:
                        X = mul(1 / (1 + r), plus(U, mul(r, V)))
                        delta = mul(k * r / (1 + r) ** 2, plus(U, mul(-1, V)))
                        B = mul(1 / (ell - k), delta)
                        A = plus(X, mul(-1, B))
                        assert dot(A, A) * power(2 * k) < Q(9, 10) ** 2
                        assert dot(B, B) * power(2 * ell) < Q(1, 10) ** 2
                        modes = [(A, k), (B, ell)]
                        reward = sum(
                            s**j * dot(b, Y) * integ(p - j - i)
                            + j
                            * r
                            * s
                            / 2
                            * sum(QP(Y, W) * integ(p - 1 - i - l) for W, l in modes)
                            for Y, i in modes
                        )
                        X = plus(mul(power(k), A), mul(power(ell), B))
                        delta = mul(power(ell), delta)
                        U = plus(X, mul((1 + r) / k, delta))
                        V = plus(X, mul(-(1 + r) / (k * r), delta))
                    else:
                        assert dot(Z, Z) == 1
                        reward = (
                            (dot(Z, U) + s**j * dot(b, Z) - Q(1, j)) * integ(p - j)
                            + r * (dot(Z, V) + k - 1 + j * s * QP(Z, Z) / 2) * integ(p - 1)
                            - (Q(k, j) + k * r) * integ(p)
                        )
                        if root is not None:
                            U = plus(mul(power(j), U), mul((1 - power(j)) / j, Z))
                            V = plus(mul(power(1), V), mul((k - 1) * (power(1) - 1), Z))
                    cost += disc * reward
                    if root is not None:
                        disc *= power(-p)
                        s *= power(1)
                return cost

            t = 1 + Q(1, 500 * ell.denominator)
            for Z, W in product((S, I, mul(-1, I)), repeat=2):
                s = Q(9, 10)
                assert value(s, [], Z) == value(s, [(Z, t)], Z)
                if sig[0] == 1 and sig[-2] == 1 and Z == W == I:
                    assert value(s, [(I, t), (None, t)], I) < value(s, [(None, t), (I, t)], I)
                assert value(s, [(Z, t), (None, t), (W, t), (None, t)], I) < 0
                assert value(s, [(Z, t), (None, t**2)], W) == value(
                    s, [(Z, t), (None, t), (None, t)], W
                )
                count += 1
    print("two-return histories and exact segment subdivision checks", count)


def brackets():
    # Lie bracket computed from both affine velocities independently.
    count = 0
    for k, h in product((2, 3, 4, 6, 12, 18), (Q(1, 100), Q(1), Q(101, 100), Q(3), Q(4))):
        j, n, p, d, b, rho, C, F = history_params(k, h)
        c = 1 / (1 + rho)
        r = 1 - c
        a, b, e = (Q(1), d), (d, Q(1)), (Q(1), Q(1))

        def add(x, y):
            return tuple(u + v for u, v in zip(x, y))

        def mul(q, x):
            return tuple(q * u for u in x)

        def dot(x, y):
            return (j * x[0] * y[0] + k * x[1] * y[1]) / Q(n)

        def polar(x, y):
            return (d * x[0] * y[0] + k * x[0] * y[1] + k * x[1] * y[0]) / n

        L = mul(c / (p - j), e)
        M = mul(r / (p - 1), e)
        assert add(mul(-1, L), mul(k - 1, M)) == mul(-k * r, e)
        assert 1 + d > j * r and dot(a, a) < 1
        for v in product(range(-3, 4), repeat=2):
            if v == (0, 0):
                continue
            Z = add(e, mul(-2 * dot(e, v) / dot(v, v), v))
            assert dot(Z, Z) == 1
            w = add(Z, mul(-1, a))
            change = (
                dot(Z, a) - 1 + c * dot(b, w) + r * j / 2 * (polar(Z, Z) - d) - k * r * dot(e, w)
            )
            E = add(Z, mul(-1, e))
            assert change == -(1 + d) * dot(E, E) / 2 + r * j / 2 * polar(E, E)
            assert change <= -(1 + d - j * r) * dot(E, E) / 2
            count += 1

        def derivative(active, along):
            # Normalized state velocities (U,V), ds/dv=1 at contact.
            Z = e if active else a
            W = e if along else a
            u = add(mul(j, a), mul(-1, W))
            v = add(a, mul(k - 1, W))
            X = add(mul(c, u), mul(r, v))
            z = (Q(0), Q(0)) if active else X
            reward = dot(Z, a) - dot(Z, Z) + c * dot(b, Z) + r * j / 2 * polar(Z, Z)
            H = (
                dot(z, a)
                + dot(Z, X)
                - 2 * dot(z, Z)
                + c * (j * dot(b, Z) + dot(b, z))
                + r * j / 2 * (polar(Z, Z) + 2 * polar(Z, z))
                - p * reward
            )
            return H + dot(L, add(mul(j, u), mul(-1, z))) + dot(M, add(v, mul(k - 1, z)))

        J = derivative(True, False) - derivative(False, True)
        ta, tb, tp = dot(a, e), dot(b, e), polar(e, e)
        assert J == k * ta + c * (j * tb - n * d) + r * j / 2 * (tp - n * d) + k * k * r * ta
        assert J == k * j * (2 * p * p - 2 * k * p - p + 1) / (p * (p * p - k * p - p + 1)) > 0
    print("switch bracket and unit direction checks", count)


def run_history():
    brackets()
    words()
    turning()
    fixed_diagnostic()
    excursions()
    certificates()
    count = 0
    for k in (2, 3, 4, 5, 8, 13, 23):
        for h in (Q(1, 100), Q(1), Q(101, 100), Q(k), Q(2 * k + 1)):
            for x in (Q(1, 10), Q(4, 5), Q(99, 100), Q(1), Q(101, 100), Q(6, 5), Q(2), Q(7)):
                model(k, h, x)
                count += 1
    print(
        "two histories | polarized arrays",
        polarized(),
        "| scalar cases",
        count,
        "| triangle tests",
        triangle(),
        "| 4 exact discriminant certificates",
    )


# Two exponential kernels and exact integration over active intervals.


def params(k, h):
    j, n = k + 1, 2 * k + 1
    p = n + Q(h)
    modes = ((k - 1, Q(k * k - 1, k * k)), (-1, Q(j, k * k)))
    A = sum(b / (p - 1 - m) for m, b in modes)
    B = sum(b / (p - j - m) for m, b in modes)
    assert sum(b / (k - m) for m, b in modes) == 1
    assert A == j * (p - 1) / (k * p * (p - k)) <= Q(2, n)
    assert B > A > 0
    return j, n, p, modes, A, B


def diag(k, D):
    n, j = 2 * k + 1, k + 1

    def dot(v, w):
        return (j * v[0] * w[0] + k * v[1] * w[1]) / n

    def q(v, w):
        return (D * v[0] * w[0] + k * (v[0] * w[1] + v[1] * w[0])) / n

    return (Q(1), D), (D, Q(1)), (Q(1), Q(1)), dot, q


def mul(u, v):
    return tuple(u * x for x in v)


def add(v, w):
    return tuple(x + y for x, y in zip(v, w))


def constants():
    count = 0
    for k, h in product((2, 3, 4, 6, 9, 17), (Q(1, 100), Q(1), Q(101, 100), Q(5))):
        j, n, p, modes, A, B = params(k, h)
        d = h / p
        for D in (d, (d + 1) / 2, Q(1)):
            a, b, I, dot, q = diag(k, D)
            ta, tb, tc = dot(a, I), dot(b, I), q(I, I)
            assert q(a, a) == dot(a, b) == D and q(a, I) == tb
            assert ta / (p - k) - 1 / p + (1 - A) * tb / (p - j) + A * tc / (2 * (p - 1)) - (
                1 - A / 2
            ) * D / h == -2 * k * j * (D - d) / (n * h * (p - k))
            m = 1 - ta
            for s in (Q(1, 2), Q(19, 20), Q(1), Q(101, 100), Q(6, 5), Q(5)):
                x = s**k
                W = add(I, mul(-x, a))
                R = s * sum(w * (s**l - 1) / l for l, w in modes)
                assert R == Q(j, k * k) * (x - 1)
                assert s * sum(w * s**l / (k - l) for l, w in modes) == x - R / j
                lam = (1 + D + Q(1, k)) * x - Q(1, k)
                for U in ((Q(1), Q(0)), (Q(0), Q(1))):
                    assert x * dot(a, U) + (x - R / j) * dot(b, U) + R * q(I, U) == lam * dot(I, U)
                G = (
                    -1
                    + x * ta
                    + (1 - A) * s * x * tb
                    + A * s * tc / 2
                    - (1 - A / 2) * s * x * x * D
                )
                assert G == -(1 - x) * (1 - D * s * ((1 - A / 2) * x + A / 2)) + m * (
                    -x + s * (A + (1 - A) * x)
                )
                if s <= 1:
                    assert G <= -Q(4, 5) * (1 - D) * (1 - x)
                else:
                    assert lam - max(A * s, R) >= Q(3, 5) * x
                    if x * x * dot(a, a) <= 1:
                        c = lam * dot(I, W) - 1 + x * x * dot(a, a) + A * s * q(W, W) / 2
                        assert c == (x - 1) * (
                            1 + Q(1, k) - (D + ta / k) * x + A * s * (D * (x - 1) / 2 - m)
                        )
                        assert c >= Q(2, 5) * (1 - D) * (x - 1)
                        assert D * (x - 1) <= m and q(W, W) <= 0
                        QW = (Q(k, j) * (1 - D) - D * (x - 1), 1 - x)
                        assert dot(QW, QW) <= Q(k * k, j * n) * (1 + Q(k, n)) * (1 - D) ** 2
                count += 1
    assert Q(119, 50) ** 4 > 32 and Q(707, 500) ** 2 < 2
    assert 3 * (Q(119, 50) - 1) <= 10 * (Q(707, 500) - 1)
    assert Q(8, 7) ** 4 > Q(5, 3) and Q(8, 7) ** 6 > 2
    assert Q(9, 16) * (Q(1, 3) + Q(2, 5) + Q(1, 7)) + Q(9, 28) < Q(5, 6)
    assert Q(4, 9) + Q(16, 9) * Q(10, 7) * Q(7, 60) < Q(3, 4)
    assert Q(5, 6) * Q(28, 75) * Q(4, 3) / (2 * Q(3, 5)) < Q(2, 5)
    assert Q(3, 4) ** 2 * Q(4, 3) / (3 * Q(5, 7)) < Q(2, 5)
    print("cross-scale kernels | calibration and comparison cases", count)


def near_power(t, z):
    """t^z on a short arc by rational binomial enclosures."""
    if z.denominator == 1:
        return t ** int(z)
    assert abs(t - 1) <= Q(1, 20) and abs(z) <= 7
    u = v = Q(1)
    for i in range(1, 21):
        u *= (t - 1) * (z - (i - 1)) / i
        if i < 20:
            v += u
    return Bounds(v - 2 * abs(u), v + 2 * abs(u))


def schedule(k, h, D, arcs, power=near_power):
    """Log scales, active arcs given as (start,stop,Z), gaps are free.
    Compute the W-form in both time orders without integrating an ODE.
    """
    j, n, p, modes, A, B = params(k, h)
    a, b, I, dot, q = diag(k, D)

    def moment(s, t, r):
        assert r < 0
        return (power(s, r) - (power(t, r) if t is not None else 0)) / (-r)

    def cross(L, R, Z, backward):
        W = {0: Z, k: mul(-1, a)}
        E = 0
        for m, w in modes:
            for i, l in product(W, repeat=2):
                # t (i) is later than v (l).
                z = 1 + i + m - p
                if backward:
                    # Integrate t from v to R, then v from L to R.
                    term = moment(L, R, z + l - m)
                    if R is not None:
                        term -= power(R, z) * (R ** (l - m) - L ** (l - m)) / (l - m)
                    term /= -z
                else:
                    term = (moment(L, R, z + l - m) - L ** (l - m) * moment(L, R, z)) / (l - m)
                E += w * q(W[i], W[l]) * term
        return E

    direct = reverse = 0
    for ii, (L, R, Z) in enumerate(arcs):
        assert dot(Z, Z) == 1
        W = {0: Z, k: mul(-1, a)}
        local = dot(Z, a) * moment(L, R, k - p) - moment(L, R, -p)
        local += (1 + B - A) * (dot(Z, b) * moment(L, R, j - p) - D * moment(L, R, n - p))
        local -= (
            A
            / 2
            * sum(q(W[i], W[l]) * moment(L, R, 1 + i + l - p) for i, l in product(W, repeat=2))
        )
        for L0, R0, Z0 in arcs[:ii]:
            assert R0 <= L
            for m, w in modes:
                for i, l in product(W, repeat=2):
                    u = Z0 if not l else mul(-1, a)
                    local += (
                        w
                        * q(W[i], u)
                        * moment(L, R, 1 + i + m - p)
                        * (R0 ** (l - m) - L0 ** (l - m))
                        / (l - m)
                    )
        direct += local + cross(L, R, Z, False)
        reverse += local + cross(L, R, Z, True)
    if isinstance(direct, Q):
        assert direct == reverse
    else:
        assert direct.lo <= reverse.hi and reverse.lo <= direct.hi
    return direct


def tests():
    count = 0
    for k, h in ((2, Q(1)), (2, Q(2)), (3, Q(1)), (4, Q(3))):
        j, n, p, modes, A, B = params(k, h)
        for D in (h / p, h / p + Q(1, 100)):
            a, b, I, dot, q = diag(k, D)
            v = (Q(1), Q(-2))
            Z = add(I, mul(-2 * dot(v, I) / dot(v, v), v))
            t = Q(101, 100)
            # The last free gap ends at y*t**4 with y <= 1.
            abs_a2 = dot(a, a)
            assert t**(8*k) * abs_a2 <= 1
            single = schedule(k, h, D, [(Q(1), None, I)])
            assert single == -2 * k * j * (D - h / p) / (n * h * (p - k))
            for U, V in product([I, Z, mul(-1, I)], repeat=2):
                assert schedule(k, h, D, [(Q(1), t, U), (t, None, U)]) == schedule(
                    k, h, D, [(Q(1), None, U)]
                )
                for y in (Q(1), 1 / t, 1 / t**5):
                    arcs = [(y, y * t, U), (y * t**2, y * t**3, V), (y * t**4, None, I)]
                    assert schedule(k, h, D, arcs) < 0
                    count += 1
    assert count == 216
    # Evaluate the same fixed example with the cross-scale functional.
    lo, hi = Q(16829, 100000), Q(16830, 100000)
    assert 3 * lo**4 - 106 * lo**2 + 3 > 0 > 3 * hi**4 - 106 * hi**2 + 3
    s, w, t = Q(100, 103), Q(201, 200), Q(51, 50)
    I = Q(1), Q(1)

    def bracket(U):
        return U.lo * 10**6 // 1, -(-U.hi * 10**6 // 1)

    values = []
    for D in (lo, hi):
        base = schedule(2, Q(101, 100), D, [(s, None, I)])
        val = schedule(2, Q(101, 100), D, [(s, s * w, I), (s * w * t, None, I)])
        assert val.hi < 0
        values.append((bracket(val), bracket(val - base)))
    print(
        "cross-scale schedules",
        count,
        "| unscaled diagnostic excess and change, millionths",
        values,
    )


def run_kernel():
    constants()
    tests()


# Rank reduction, coefficient signs and bounds for changes of direction.


def coefficients(f, degree):
    # Newton forward differences on integral arguments, converted to powers.
    v = [f(Q(i)) for i in range(degree + 2)]
    c = [Q(0)] * (degree + 1)
    b = [Q(1)]
    for i in range(degree + 1):
        for l, y in enumerate(b):
            c[l] += v[0] * y / factorial(i)
        b = [u - i * w for u, w in zip([0] + b, b + [0])]
        v = [z - y for y, z in zip(v, v[1:])]
    assert v == [0] and min(c) > 0
    return c


def early():
    # Maximal gain above a free past, for an arbitrary bounded future.
    for s, A in [(Q(19, 20), Q(2, 5)), (Q(1), Q(2, 7)), (Q(1), Q(1, 5))]:
        a = s * A
        t = Q(7, 20) if A > Q(1, 5) else Q(1, 5)
        b = 1 + s - a / t
        c = -s + a / 2 * (1 + 1 / t)
        f = -1 + a / 2 * (1 + t + 1 / t)
        assert b > 0 and c + b * b / (4 * a) > 0 and b + 2 * c * Q(9, 10) > 0
        for x, bound in [(Q(41, 50), 0), (Q(9, 10), Q(11, 500))]:
            z = min(1, b * x / (2 * a))
            # Rebuild the bound directly from (18), including the -1
            # in the lower estimate 2*z*z-1 for the full-rank quadratic.
            raw = -1 + (1 + s) * x * z - (1 - A / 2) * s * x * x - a / 2 * (2 * z * z - 1)
            raw += a / 2 * (t + (1 - 2 * x * z + x * x) / t)
            assert raw == f + c * x * x + b * x * z - a * z * z < bound
            if x == Q(9, 10):
                assert (
                    raw == {Q(2, 5): Q(1493, 70000), Q(2, 7): Q(83, 4900), Q(1, 5): -Q(1, 250)}[A]
                )

    def rank(k, one):
        j, n = k + 1, 2 * k + 1
        q = k / j
        cap = Q(817, 1000) if k == 2 else Q(1)
        s = Q(19, 20) if k == 2 else Q(1)
        a = 2 * s / n
        x = Q(9, 10)
        if one:
            t = Q(4, 5)
            R = Q(97, 100) - a / 2 * (t + q * (1 + x * x * j / n) / t + 2 * k / n + 2 * cap)
            V = (j * (x - a * (x * q / t + q + cap)) ** 2 + k * (x * s - a * (1 + cap)) ** 2) / n
        else:
            t = Q(3, 5)
            R = Q(97, 100) - a / 2 * (t + q * (1 + x * x * j / (2 * n)) / t + cap)
            V = x * x * (j * (1 - a * q / t) ** 2 + (k - 1) * s * s) / (2 * n)
        return R, R**2 - V

    for b in [True, False]:
        assert min(rank(Q(2), b)) > 0
        for i in (0, 1):

            def f(u):
                k = u + 3
                # n^2 j clears the denominators, up to fixed numeric factors.
                return rank(k, b)[i] * ((2 * k + 1) ** 2 * (k + 1)) ** (i + 1)

            coefficients(f, 3 * (i + 1))
    assert Q(817, 1000) ** 2 > Q(2, 3)
    assert Q(11, 500) * Q(4, 41) * Q(50, 41) ** 5 < Q(3, 500)
    print("early-time gain | rank polynomials and full rank tests passed")


def late():
    def slack(k, x, D):
        n = 2 * k + 1
        r = 1 - D
        z = 1 - D * x + (1 - x) / k + r * x / n - Q(21 if k == 2 else 19, 50) * r
        if k == 2:
            return z - Q(4, 7) * r * (Q(2, 5) * r - D * (x - 1) / 2)
        return z - Q(6, 49) * Q(63, 50) * r * r

    for k, lo, hi, pow_x, pow_D in [
        (Q(2), Q(57, 50), Q(71, 50), 2, 5),
        (Q(3), Q(7, 5), Q(2), 1, 2),
    ]:
        assert lo**pow_D < 2 and hi**pow_x >= 2
        assert slack(k, 2, Q(0)) > 0
        assert slack(k, Q(4, 3) if k == 2 else Q(10, 7), Q(1, 2)) > 0

        def f(u):
            z = (lo + hi * u) / (1 + u)
            return (
                slack(k, z**pow_x, z ** (-pow_D))
                * z ** (2 * pow_D)
                * (1 + u) ** (2 * pow_D + pow_x)
            )

        coefficients(f, 2 * pow_D + pow_x)
    # Endpoint k=infinity for the coarser k>=3 test.
    assert Q(19, 50) + Q(6, 49) * Q(63, 50) < Q(7, 12) and Q(5, 7) ** 2 > Q(1, 2)
    assert Q(63, 50) ** 3 > 2 and Q(10, 7) ** 2 > 2
    assert Q(4, 3) ** 5 > 4
    print("delayed free choices | two polynomial intervals passed")


def log_bounds(x):
    # positive atanh series
    z = (x - 1) / (x + 1)
    assert 0 <= z < 1
    a = sum(2 * z ** (2 * i + 1) / (2 * i + 1) for i in range(12))
    return a, a + 2 * z**25 / (25 * (1 - z * z))


def estimates():
    # Rank reduction
    assert Q(3, 4) * Q(47, 50) > Q(7, 10)
    assert Q(47, 50) ** 2 < Q(9, 10)
    assert Q(2, 5) * Q(19, 18) < Q(423, 1000) and Q(19, 18) ** 2 > Q(10, 9)
    assert Q(3, 4) * Q(19, 18) < Q(4, 5)
    assert Q(3, 10) + Q(1, 10) * Q(7, 10) ** 2 < Q(3, 5) ** 2
    assert Q(1, 4) * (1 + Q(7, 10) ** 2) < Q(611, 1000) ** 2
    assert Q(85, 100) - Q(1, 2) - Q(1, 100) - Q(611, 1000) + Q(1, 2) - Q(423, 2000) > 0
    assert (Q(976, 1000) - Q(352, 1000)) ** 2 > Q(3, 10) + Q(94, 100) ** 2 / 10
    assert Q(423, 1000) * (Q(2, 5) + Q(817, 2000)) < Q(343, 1000)
    assert 1 - Q(655, 1000) - Q(6, 100) * Q(3, 7) > Q(20, 63) * (Q(3, 7) + Q(87, 200))
    # Lower slope on the active set
    a = Q(67, 100)
    assert a**2 < Q(9, 20) < Q(68, 100) ** 2

    def prim(z):
        return Q(3, 4) * (2 * (z**3 / 3 + z**5 / 5) - Q(9, 10) * (z + z**3 / 3))

    assert prim(Q(1)) - prim(a) + Q(1, 5000) < Q(24, 100)
    assert 1 - Q(2, 5) * Q(52, 1000) - Q(19, 18) * (
        Q(2, 5) * Q(24, 100) + Q(2, 5) * Q(817, 1000)
    ) > Q(53, 100)
    assert 1 - Q(36, 1000) / 2 - Q(20, 63) * (Q(87, 100) + Q(11, 20)) > Q(1, 2)
    assert 1 - Q(36, 1000) / 2 - Q(20, 81) * (1 + Q(11, 20)) > Q(1, 2)
    assert Q(6, 10) - Q(327, 1000) ** 2 / (4 * Q(4, 5)) > Q(53, 100)
    assert Q(948, 1000) ** 2 < Q(9, 10) and Q(964, 1000) ** 3 < Q(9, 10)
    # Convolution weights
    assert Q(9, 16) * (Q(1, 3) + Q(2, 5) + Q(1, 7)) < Q(494, 1000)
    for x, C in [
        (Q(1), Q(62, 100)),
        (Q(6, 5), Q(82, 100)),
        (Q(3, 2), Q(108, 100)),
        (Q(2), Q(14, 10)),
    ]:
        assert Q(494, 1000) + Q(9, 8) * log_bounds(x * 10 / 9)[1] < C
    for x, C, b in [
        (Q(1), Q(62, 100), Q(11, 10)),
        (Q(6, 5), Q(75, 100), Q(5, 4)),
        (Q(2), Q(11, 10), Q(43, 25)),
    ]:
        assert b**3 > (x * 10 / 9) ** 2
        assert Q(4, 9) + Q(8, 9) * (b - 1) < C
    assert Q(6, 5) ** 5 < (1 + Q(7, 6) * Q(1, 2)) ** 2

    def hs(a, b):
        return (
            (b - a) + Q(4, 9) * log_bounds((b - 1) / (a - 1))[1] - log_bounds(b / a)[0] / 9
        ) / 2

    assert hs(Q(6, 5), Q(3, 2)) < Q(342, 1000)
    assert hs(Q(3, 2), Q(2)) < Q(389, 1000)
    assert (Q(4, 5) + log_bounds(Q(5))[1]) / 3 < Q(81, 100)
    k2 = (
        Q(82, 100) * Q(13, 15) ** 2 * Q(7, 6)
        + Q(108, 100) * Q(342, 1000)
        + Q(14, 10) * Q(389, 1000)
    )
    other = Q(75, 100) * Q(6, 5) ** 2 * Q(7, 6) * Q(2, 3) + Q(11, 10) * Q(81, 100)
    assert Q(6, 25) * k2 / Q(106, 100) < Q(38, 100)
    assert (
        Q(3, 4) * Q(7, 6) * Q(2, 3) + Q(11, 10) * (Q(4, 5) + Q(9, 16) * Q(161, 100)) / 3
    ) / 4 < Q(34, 100)
    assert other * Q(3, 16) < Q(34, 100)
    assert Q(32, 100) ** 2 > Q(1, 10) and Q(69, 100) ** 2 > Q(62, 100) * Q(10, 9) * Q(2, 3)
    assert Q(69, 100) ** 2 > Q(62, 100) * Q(2, 3) ** 2
    assert Q(1, 4) * Q(101, 100) ** 2 < Q(29, 100)
    # Ordered interaction, and the determinant surplus
    assert 1 - log_bounds(Q(2))[0] < Q(31, 100)
    assert 2 * Q(3, 5) ** 2 * Q(31, 100) / 4 < Q(6, 100)
    assert Q(4, 5) * (Q(1, 24) - Q(1, 32) + Q(1, 160)) > Q(13, 1000)
    assert Q(3, 2) * Q(5, 1000) / Q(9, 10) ** 2 * (log_bounds(Q(2))[1] - Q(1, 2)) / 2 < Q(3, 1000)
    assert Q(3, 10) - Q(29, 100) == Q(39, 100) - Q(38, 100) == Q(35, 100) - Q(34, 100) > 0
    print("cross-scale estimates | rank, angular costs and strict margins passed")


def angular():
    count = 0
    for k, h in product((2, 3, 4, 9, 20), (Q(1, 100), Q(1), Q(101, 100), Q(5))):
        j, n, p, modes, A, B = params(k, h)
        d = h / p
        assert A <= 2 * (1 - d) / n
        for D in (d, Q(1)):
            a, b, I, dot, q = diag(k, D)
            for x, y, R in product(
                (Q(9, 10), Q(1), Q(3)), (Q(3, 5), Q(1), Q(2)), (Q(-1, 4), Q(0), Q(4))
            ):
                U = (Q(3, 7), Q(-5, 9))
                V = x * dot(U, a) + y * dot(U, b) + R * q(U, I)
                Z = add(U, mul(-dot(I, U), I))
                mean = x * dot(a, I) + y * dot(b, I) + R * q(I, I)
                assert V == mean * dot(I, U) + (y + R / j - x) * dot(b, Z)
                assert dot(b, b) - dot(b, I) ** 2 == Q(k * j, n * n) * (1 - D) ** 2
                count += 1
    print("mean and transverse coefficients", count)


def run_global():
    early()
    late()
    estimates()
    angular()


# Independent integrations in two time orders for sparse matrices in dimension five.


MATRIX_DEGREE = 2
MATRIX_DIM, MATRIX_COMPLEMENT = 5, 3
MATRIX_SETS = list(combinations(range(MATRIX_DIM), MATRIX_DEGREE))
MATRIX_SIZE = len(MATRIX_SETS)
MATRIX_IDENTITY = {(J, J): Q(1) for J in MATRIX_SETS}
MATRIX_ZERO = {}


def matrix_dot(L, R):
    return sum((v * R.get(i, 0) for i, v in L.items()), Q(0)) / MATRIX_SIZE


def matrix_mix(a, L, b, R):
    return {i: a * L.get(i, 0) + b * R.get(i, 0) for i in L.keys() | R.keys()}


def matrix_from_ray(L):
    return matrix_mix(
        1, MATRIX_IDENTITY, -2 * matrix_dot(L, MATRIX_IDENTITY) / matrix_dot(L, L), L
    )


def matrix_sign(S):
    return (-1) ** sum(u > v for u, v in combinations(S, 2))


def matrix_power(s, e):
    e = Q(e)
    if e.denominator == 1:
        return s ** int(e)
    assert e.denominator in (2, 4)
    t = Q(isqrt(s.numerator), isqrt(s.denominator))
    assert t * t == s
    return matrix_power(t, e * 2)


def matrix_score(sigma, p, path, check_cap=True):
    _, _, p, modes, A, B = params(MATRIX_DEGREE, p - MATRIX_DIM)
    D = prod(sigma)
    dirs = set(range(MATRIX_DIM))
    a = {(J, J): prod(sigma[i] for i in J) for J in MATRIX_SETS}
    b = {(J, J): prod(sigma[i] for i in dirs.difference(J)) for J in MATRIX_SETS}
    cache = {}

    def polar(L, R):
        key = (tuple(sorted(L.items())), tuple(sorted(R.items())))
        if key in cache:
            return cache[key]
        val = Q(0)
        for (G, H), u in L.items():
            for (J, T), v in R.items():
                if set(G) & set(J) or set(H) & set(T):
                    continue
                (p0,) = dirs.difference(G, J)
                (p1,) = dirs.difference(H, T)
                if p0 == p1:
                    val += (
                        matrix_sign(G + J + (p0,)) * matrix_sign(H + T + (p1,)) * sigma[p0] * u * v
                    )
        cache[key] = val / (MATRIX_SIZE * MATRIX_COMPLEMENT)
        return cache[key]

    assert polar(a, a) == D
    past = future = Q(0)
    for i, (l, r, Z) in enumerate(path):
        if Z is None:
            if check_cap:
                assert matrix_dot(a, a) * r ** (2 * MATRIX_DEGREE) <= 1
            continue
        assert matrix_dot(Z, Z) == 1 or (l**MATRIX_DEGREE >= 2 and matrix_dot(Z, Z) < 1)
        assert polar(a, Z) == matrix_dot(b, Z) == polar(Z, a)

        def J(e):
            assert e < 0
            return ((0 if r is None else matrix_power(r, e)) - matrix_power(l, e)) / e

        # Direct (17). Accumulate preceding W modes explicitly.
        W = {0: Z, MATRIX_DEGREE: matrix_mix(-1, a, 0, MATRIX_ZERO)}
        vi = matrix_dot(a, Z) * J(MATRIX_DEGREE - p) - matrix_dot(Z, Z) * J(-p)
        vi += (1 + B - A) * (matrix_dot(b, Z) * J(MATRIX_COMPLEMENT - p) - D * J(MATRIX_DIM - p))
        for u, L in W.items():
            for v, R in W.items():
                vi -= A / 2 * polar(L, R) * J(1 + u + v - p)
            for m, c in modes:
                for v, R in W.items():
                    vi += (
                        c
                        * polar(L, R)
                        * (J(1 + u + v - p) - l ** (v - m) * J(1 + u + m - p))
                        / (v - m)
                    )
                for q, t, M in path[:i]:
                    if M is None:
                        continue
                    for v, R in ((0, M), (MATRIX_DEGREE, W[MATRIX_DEGREE])):
                        vi += (
                            c
                            * polar(L, R)
                            * J(1 + u + m - p)
                            * (t ** (v - m) - q ** (v - m))
                            / (v - m)
                        )
        past += vi
        # Independent (18). Future Z includes the free intervals.
        fi = (
            -matrix_dot(Z, Z) * J(-p)
            + matrix_dot(a, Z) * J(MATRIX_DEGREE - p)
            + matrix_dot(b, Z) * J(MATRIX_COMPLEMENT - p)
        )
        fi -= (1 - A / 2) * D * J(MATRIX_DIM - p) + A / 2 * polar(Z, Z) * J(1 - p)
        for m, c in modes:
            h = p - 1 - m
            for u, L in W.items():
                # K_+ of Z on the current active interval.
                end = (
                    matrix_power(r, -h) * (r ** (u - m) - l ** (u - m)) / (u - m)
                    if r is not None
                    else 0
                )
                fi += c * polar(L, Z) * (J(1 + u - p) - end) / h
                if r is None:
                    continue
                # Constant or free controls on every subsequent interval.
                for q, t, M in path[i + 1 :]:
                    v, R = (MATRIX_DEGREE, a) if M is None else (0, M)
                    fi += (
                        c
                        * polar(L, R)
                        * (r ** (u - m) - l ** (u - m))
                        / (u - m)
                        * (
                            (matrix_power(t, v - h) if t is not None else 0)
                            - matrix_power(q, v - h)
                        )
                        / (v - h)
                    )
        future += fi
    assert isinstance(past, Q) and isinstance(future, Q) and past == future
    return past


def run_matrix():
    assert __debug__
    one = Q(1)
    L = matrix_from_ray(
        {(J, MATRIX_SETS[(i + 2) % MATRIX_SIZE]): Q(2 - i % 3) for i, J in enumerate(MATRIX_SETS)}
        | {(MATRIX_SETS[0], MATRIX_SETS[0]): Q(-3)}
    )
    U = matrix_from_ray(
        {
            (J, MATRIX_SETS[(5 * i + 2) % MATRIX_SIZE]): Q(1 + i % 2)
            for i, J in enumerate(MATRIX_SETS)
        }
    )
    count = vertices = 0
    for p in (6, 7):
        d = Q(p - 5, p)
        P = (one, one, Q(9, 10), Q(4, 5), Q(1, 2))
        for V in [MATRIX_IDENTITY, L, U]:
            for H in [MATRIX_IDENTITY, U]:
                path = [
                    (Q(3, 4), Q(4, 5), H),
                    (Q(4, 5), Q(19, 20), None),
                    (Q(19, 20), Q(39, 40), V),
                    (Q(39, 40), Q(99, 100), None),
                    (Q(99, 100), Q(101, 100), L),
                    (Q(101, 100), Q(21, 20), None),
                    (Q(21, 20), Q(3, 2), U),
                    (Q(3, 2), None, H),
                ]
                val = matrix_score(P, p, path)
                assert val <= -(prod(P) - d) / (250 * MATRIX_DEGREE * (1 - d))
                chord = Q(0)
                for end in product((Q(0), Q(1)), repeat=3):
                    wt = prod(q if z else 1 - q for z, q in zip(end, P[2:]))
                    chord += wt * matrix_score((one, one) + end, p, path, False)
                    vertices += 1
                assert chord == val
                count += 1
    # A low minor norm lets the true control stay free beyond x = 2.
    P = (one,) + (Q(1, 2),) * 4
    p = Q(21, 4)

    def perfect(r):
        return r**4

    for V in (MATRIX_IDENTITY, L, U):
        path = [
            (perfect(Q(99, 100)), one, V),
            (one, perfect(Q(11, 10)), None),
            (perfect(Q(11, 10)), None, U),
        ]
        assert path[1][1] ** MATRIX_DEGREE > 2
        assert prod(P) > (p - MATRIX_DIM) / p
        assert matrix_score(P, p, path) < 0
        count += 1
    print(
        "matrix schedules | two time orders",
        count,
        "| partial-isometry vertex evaluations",
        vertices,
    )


# Displaced starts, critical profiles and signed cutoff tests.


def check_delay():
    # The actual row sums on a displaced active half-line. S and u
    # are multiplicative scales, so t = log(S*u).
    count = 0
    for k in (2, 3, 4, 7, 12, 23):
        for h in (Q(1, 100), Q(1), Q(101, 100), Q(2 * k + 1), Q(7 * k), Q(100 * k)):
            j, n, p, modes, A, B = params(k, h)
            d = h / p
            for S in (Q(1), Q(101, 100), Q(6, 5), Q(3, 2), Q(4), Q(29)):
                X = S**k
                assert (X - 1) ** 2 >= k * k * (S - 1) ** 2 * S ** (k - 1)
                for u in (Q(1), Q(1001, 1000), Q(11, 10), Q(2), Q(21)):
                    s = S * u
                    x = s**k
                    y = s * X * sum(c * u**l / (k - l) for l, c in modes)
                    R = s * sum(c * (u**l - 1) / l for l, c in modes)
                    zeta = y + R / j - x
                    assert R == S * j * (u**k - 1) / k**2
                    assert zeta == (S - 1) * x - S * (X - 1) * (u**k - 1) / k**2
                    assert 0 <= zeta <= (S - 1) * x
                    assert y >= Q(3, 4) * x and 0 <= R <= Q(3, 4) * x
                    v = (j * x + k * (y + 2 * R)) / n
                    assert v >= 2 or x < 2
                    assert v >= x / 2 and (v - x / 2) ** 2 >= Q(k, j) * max(A * s, R) ** 2
                    count += 1

                def integral(D):
                    a, b, I, dot, q = diag(k, D)
                    return (
                        -1 / p
                        + X * dot(a, I) / (p - k)
                        + (1 - A) * S * X * dot(b, I) / (p - j)
                        + A * S * q(I, I) / (2 * (p - 1))
                        - (1 - A / 2) * S * X**2 * D / h
                    )

                scalar = integral(d)
                assert p * scalar == -(X - 1) * (S * X - 1) + A / 2 * S * (X - 1) ** 2
                ang = (S - 1) ** 2 * X / (4 * (p - k))
                loss = S * (X - 1) ** 2 / p
                assert ang <= loss / (2 * k * k)
                assert scalar + ang <= -loss / 2
                assert integral(Q(1)) < 0 and integral(Q(1)) <= -Q(4, 5) * loss
                for D in (d, (1 + d) / 2, Q(1)):
                    assert integral(D) + (1 - D) * ang <= -loss / 2
                if X >= 2:
                    assert loss / 2 >= S**n / (8 * p)
    print("delayed switch | kernel and angular tests", count, "| scalar factorization passed")


def high_p():
    # Large-p bounds for early choices, weighted late sets and their scalar cost.
    assert log_bounds(Q(2))[0] > Q(2, 3)
    assert log_bounds(Q(5, 2))[1] < Q(92, 100)
    assert Q(6, 5) ** 5 > 2 and Q(3, 2) ** 2 > 2
    near2 = Q(82, 100) * Q(13, 15) ** 2 * Q(3, 2)
    assert Q(24, 106) * (near2 + Q(108, 100) * Q(342, 1000)) < Q(3, 10)
    for k, x0 in [(3, Q(1)), (4, Q(6, 5))]:
        a = Q(3, 4) * x0**2 * 3 / k + Q(11, 10) * (Q(3, 10) + Q(92, 100)) / k
        assert a / 4 < Q(3, 10)
    count = 0
    for k in range(2, 20):
        j, n = k + 1, 2 * k + 1
        for h in (Q(n), Q(2 * n), Q(7 * n), Q(97 * n)):
            _, _, p, modes, A, _ = params(k, h)
            d = h / p
            assert A <= 1 / Q(n)
            for D in (d, (1 + d) / 2, Q(1)):
                # Use a rational scale s, x=s^k. Bisect right up to
                # the inherited cap s^n D <= 1.
                l, r = Q(1), Q(6, 5)
                for _ in range(22):
                    u = (l + r) / 2
                    if D * u**n <= 1:
                        l = u
                    else:
                        r = u
                for s in (Q(1), (1 + l) / 2, l):
                    x = s**k
                    assert x <= Q(3, 2) and D * s**n <= 1
                    t = x - 1
                    assert s**n >= 1 + Q(n, k) * t * (1 + Q(j, 2 * k) * t)
                    assert j >= 2 + Q(j, k) * t
                    m = Q(k, n) * (1 - D)
                    assert D * t <= m
                    a, b, I, dot, q = diag(k, D)
                    W = (1 - x, 1 - x * D)
                    lam = (1 + D + Q(1, k)) * x - Q(1, k)
                    C = lam * dot(I, W) - 1 + x * x * dot(a, a) + A * s * q(W, W) / 2
                    core = 1 - D * x - t / k + (1 - D) * x / n
                    assert C == t * (core + A * s * (D * t / 2 - m))
                    assert core >= Q(j, n) * (1 - D)
                    assert C >= Q(48, 100) * (1 - D) * t
                    count += 1
    print("p >= 2n | free-time cost cases", count, "| angular constants passed")


def missing(sig):
    return 1 - prod(sig) - sum((1 - s) * prod(sig[:i] + sig[i + 1 :]) for i, s in enumerate(sig))


def geometric():
    count = 0
    for n in range(3, 10):
        for a, b, c in product((Q(0), Q(1, 5), Q(1, 2), Q(9, 10), Q(1)), repeat=3):
            sig = (Q(1),) * (n - 3) + tuple(sorted((a, b, c), reverse=True))
            D = prod(sig)
            rho = missing(sig)
            pairs = sum((1 - u) * (1 - v) for u, v in combinations(sig, 2))
            assert rho <= pairs <= comb(n, 2) * rho
            assert (rho == 0) == (sig[-2] == 1)
            if D:
                d = min(D, Q(2, 3))
                # Aligned singular value distance to diag(1,...,1,d).
                loss = sum(1 - u for u in sig[:-1])
                assert loss + sig[-1] - d <= D - d + 2 * loss
                assert loss <= 2 * n * (pairs + D - d) / (1 - d)
            if n % 2 == 0:
                k = n // 2
                terms = [prod(t) for t in combinations(sig, k)]
                avg = sum((u + v) ** 2 for u, v in zip(terms, reversed(terms))) / len(terms)
                assert avg <= (1 + D - rho / 4) ** 2
            count += 1
    # Uniform lower gaps from the rank comparisons in §5.2.
    assert Q(85, 100) - Q(1, 100) - Q(611, 1000) - Q(423, 2000) > Q(1, 200)
    assert min(Q(352 - 343, 1000), Q(319 - 275, 1000), Q(26, 100) - Q(20, 81)) > Q(1, 200)
    print("singular-value defect | cases", count)


def paths():
    # Test violated past cap, cap-compliant future with a return, and
    # arbitrary ball controls at large scales. matrix_score recomputes both time orders.
    one = Q(1)
    J = MATRIX_SETS
    I = MATRIX_IDENTITY
    # Cross-check the two examples in §7.3 against the two-time integral.
    sig = (one,) * 4 + (Q(1, 6),)
    assert matrix_score(sig, Q(6), [(Q(6, 5), None, I)]) == -Q(71005, 4478976)
    sig = (one,) + (Q(1, 2),) * 3 + (Q(8, 21),)
    S, r = Q(11, 10) ** 4, Q(9, 8) ** 4
    v = matrix_score(sig, Q(21, 4), [(S, r, None), (r, None, I)])
    assert -Q(113, 1000) < v < -Q(112, 1000) < -Q(5, 231)
    U = matrix_from_ray({(J[0], J[0]): one, (J[1], J[5]): Q(1, 2)})
    small = matrix_mix(Q(2, 3), I, Q(1, 3), U)
    assert matrix_dot(small, small) < 1
    off = 0
    for p in (6, 10, 11, 15, 31):
        d = Q(p - 5, p)
        for a, b in [
            (one, d),
            ((one + d) / 2, 2 * d / (one + d)),
            ((one + d) / 2, (one + d) / 2),
            (one, one),
        ]:
            sig = (one, one, one, a, b)
            D = prod(sig)
            assert D >= d
            for S in (Q(1), Q(21, 20), Q(3, 2), Q(3)):
                for Z in (I, U, small, MATRIX_ZERO):
                    if S**2 < 2 and matrix_dot(Z, Z) < 1:
                        continue
                    v = matrix_score(sig, p, [(S, S * Q(51, 50), Z), (S * Q(51, 50), None, U)])
                    assert v <= -(S ** (1 - p)) * (S**2 - 1) ** 2 / (2 * p)
                    if S**2 >= 2:
                        assert v <= -(S ** (5 - p)) / (8 * p)
                    if S == 1:
                        assert v <= -missing(sig) * Q(2, 1) ** (-p) / (200 * p)
                    off += 1
    # Independent two-component implementation at critical D.
    count = 0
    for k, p in ((2, 6), (2, 10), (2, 18), (3, 16), (4, 29)):
        n = 2 * k + 1
        d = Q(p - n, p)
        a, b, I, dot, q = diag(k, d)
        for S in (one, Q(51, 50), Q(5, 4), Q(4)):
            val = schedule(k, p - n, d, [(S, None, I)])
            A = params(k, p - n)[4]
            X = S**k
            assert val * p * S**p == -(X - 1) * (S * X - 1) + A * S * (X - 1) ** 2 / 2
            assert (val == 0) == (S == one)
        u = 1 + Q(1, 50 * p)
        assert dot(a, a) * u ** (8 * k) < 1
        for start in (one / u, one, u):
            v = schedule(k, p - n, d, [(start, u**2, I), (u**3, None, I)])
            assert v < 0
            count += 1
    print(
        "critical cutoff | matrix paths",
        off,
        "| radial factorizations",
        20,
        "| schedules with returns",
        count,
    )


def exponent_change():
    # Same controls, same prescribed start, two adjacent integer exponents.
    # On t>=0, |W| and |K_-W| are <=2x. The undiscounted integrand
    # and its derivative in p are bounded by 10*s^n and 6*s^n.
    J = MATRIX_SETS
    Z = matrix_from_ray({(J[0], J[0]): Q(2), (J[1], J[7]): Q(-1)})
    count = 0
    for p in (7, 10, 11, 12, 22):
        p0 = p - 1
        d = Q(p - 5, p)
        D = Q(p0 - 5, p0)
        assert d / 2 <= D < d and p - p0 == Q(p * p0, 5) * (d - D)
        for b in (Q(1), (1 + D) / 2):
            sig = (Q(1),) * 3 + (b, D / b)
            for S in (Q(1), Q(101, 100), Q(7, 5)):
                for U in (MATRIX_IDENTITY, Z):
                    arcs = [(S, S * Q(11, 10), U), (S * Q(11, 10), None, MATRIX_IDENTITY)]
                    lo = matrix_score(sig, p0, arcs)
                    hi = matrix_score(sig, p, arcs)
                    assert lo <= -missing(sig) * Q(2, 1) ** (-p0) / (200 * p0)
                    assert abs(hi - lo) <= (p - p0) * (Q(6, p0 - 5) + Q(10, (p0 - 5) ** 2))
                    count += 1
    print("fixed-path exponent changes across the determinant threshold", count)


def signed():
    # Critical profile and gain for the other dimensions, equation (11).
    prof = perturb = 0
    for n, h in product((3, 4, 5, 6, 7, 8), (1, 2, 6, 19)):
        p = n + h
        d = Q(h, p)
        if n == 3 or n % 2 == 0:
            c, m = (2, 2) if n == 3 else (1, n // 2)

            def integral(D, z):
                return D / h - (c + D) * z**m / (h + m) + Q(c, p) * z**n

            assert integral(d, Q(1)) == 0
            assert (c + d) * m / (h + m) == Q(c * n, p)
            for z, D in product(
                (Q(0), Q(1, 9), Q(1, 2), Q(5, 6), Q(1)), (Q(0), d / 2, d, (1 + d) / 2, Q(1))
            ):
                val = integral(D, z)
                assert val == integral(d, z) + (D - d) * (Q(1, h) - z**m / (h + m))
                bound = Q(m, h * (h + m)) * max(D - d, 0) - Q(1, h) * max(d - D, 0)
                if z <= Q(1, 2):
                    bound += integral(d, Q(1, 2))
                assert isinstance(bound, Q) and val >= bound
                prof += 1
        # Operator norm and determinant changes for a signed diagonal
        # rank-one error. H stands for eta*Df, u for the added last entry.
        for a, u, T in product(
            (Q(-1, 8), Q(1, 8), d, Q(3, 4), Q(1)),
            (Q(-1, 3), Q(-1, 20), Q(0), Q(2, 5)),
            (Q(1, 4), Q(1), Q(7, 4)),
        ):
            H = (Q(1),) * (n - 1) + (a,)
            A = H[:-1] + (a + u,)
            G = max(map(abs, A))
            e = abs(u)
            D = prod(A) / G**n
            assert G > 2 * e and G / 2 <= max(map(abs, H)) <= 3 * G / 2
            W = G**n * min(G, T) ** h
            loss = max(d - D, 0) * W
            assert loss <= 2**h * max(d - prod(H), 0) + 2 * n * Q(3, 2) ** (n - 1) * e / G * W
            q = (p + max(n, p - 1)) * Q(1, 2)
            dq = 1 - n / q
            assert d - dq <= max(D - dq, 0) + max(d - D, 0)
            assert q / (q - p + 1) > p and (p - 1) / q + (q - p + 1) / q == 1
            perturb += 1
    print("critical profiles", prof, "| signed rank-one perturbations", perturb)


def run_endpoint():
    check_delay()
    high_p()
    geometric()
    paths()
    exponent_change()
    signed()


def main():
    if not __debug__:
        raise RuntimeError("Assertions are required. Run Python without -O or -OO.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--certificate",
        action="store_true",
        help="run the shorter algebra and spatial checks only",
    )
    args = parser.parse_args()
    symbolic_core()
    tail_kernels()
    spatial_cancellation()
    mixed_determinants()
    cutoff_examples()
    portable_bounds()
    polynomial_certificates()
    cubic()
    minors_and_moments()
    if args.certificate:
        print("PASS: certificate subset only")
        return
    shell()
    tetrahedra()
    bernstein()
    triangles()
    mixed_obstruction()
    switching()
    improved_range()
    cylindrical_pair()
    sector_checks()
    target_checks()
    run_history()
    run_kernel()
    run_global()
    run_matrix()
    run_endpoint()
    print("PASS: full exact test suite")


if __name__ == "__main__":
    main()
