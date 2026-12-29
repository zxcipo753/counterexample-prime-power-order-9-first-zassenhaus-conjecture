#!/usr/bin/env python3
"""Exact finite checks for the order-nine unit in the accompanying paper.

Uses Python 3.8+ and the standard library.  The checks do not enumerate G,
compute the final integral conjugator, or prove the general algebra lemmas.
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations_with_replacement, product
from math import comb, factorial, gcd, isqrt, prod

Q, ZETA, N, ORDER = 1009, 337, 10, 9
A = (1, 2, 4, 5, 7, 8, 0, 0, 0, 0)
H = (0, 0, 0, 0, 0, 0, 3, 6, 0, 0)
K = (0, 0, 0, 0, 0, 0, 0, 0, 3, 6)


def check(condition, what):
    if not condition:
        raise AssertionError(what)


def add(x, y):
    return tuple((u + v) % ORDER for u, v in zip(x, y))


def power(x, j):
    return tuple(j * u % ORDER for u in x)


C = add(A, H)
B = add(C, K)
LABELS = (A, C, B)


def check_group():
    check(all(Q % j for j in range(2, isqrt(Q) + 1)), "field prime")
    check(pow(ZETA, 9, Q) == 1 and pow(ZETA, 3, Q) != 1, "primitive ninth root")
    for x in (*LABELS, H, K):
        check(len(x) == N and sum(x) % 9 == 0, "determinant")
        check(prod(pow(ZETA, v, Q) for v in x) % Q == 1, "field determinant")
    check(len({tuple(sorted(x)) for x in LABELS}) == 3, "distinct classes")
    check([x.count(0) for x in LABELS] == [4, 2, 0], "fixed-space dimensions")
    check(len({power(x, 3) for x in LABELS}) == 1, "common cube")
    check(tuple(pow(ZETA, 3 * i, Q) for i in A) == (374, 634) * 3 + (1,) * 4,
          "common cube in the ground field")
    check(any(power(A, 3)) and not any(power(A, 9)), "order nine")
    for x, j in product(LABELS, range(9)):
        y = power(x, j)
        if gcd(j, 9) == 1:
            check(sorted(y) == sorted(x), "rational class")
        else:
            check(y == power(A, j), "power identity")
    # r swaps coordinates 7 and 8 and changes the sign on coordinate 9.
    # Monomial matrices are (permutation of basis indices, column scalars).
    one = (tuple(range(N)), (1,) * N)
    r = ((0, 1, 2, 3, 4, 5, 7, 6, 8, 9), (1,) * 8 + (Q - 1, 1))

    def diag(x):
        return (one[0], tuple(pow(ZETA, j, Q) for j in x))

    def mul(x, y):
        p, u = x
        s, v = y
        return (tuple(p[i] for i in s), tuple(u[i] * z % Q for i, z in zip(s, v)))

    invs = sum(i > j for m, i in enumerate(r[0]) for j in r[0][m + 1:])
    check((-1)**invs * prod(r[1]) % Q == 1 and mul(r, r) == one, "reflection")
    h, a = diag(H), diag(A)
    check(mul(mul(r, h), r) == mul(h, h), "S3 relation")
    group = [mul(diag(power(H, i)), s) for i in range(3) for s in (one, r)]
    check(len(set(group)) == 6, "S3 embedding")
    for p, u in group:
        check(p[:2] == (0, 1) and u[:2] == (1, 1), "root commutation")
        check(mul((p, u), a) == mul(a, (p, u)), "centralizes a")
    for x in LABELS:
        ratio = pow(ZETA, (x[0] - x[1]) % 9, Q)
        check(ratio * ZETA % Q == 1, "action on root parameters")
        check(pow(ratio, 9, Q) == 1 and pow(ratio, 3, Q) != 1, "weight orbit length")
    roots = [(i, j) for i in range(N) for j in range(N) if i != j]
    reached = {(0, 1)}
    while True:
        new = {y for y in roots if any(x[0] == y[0] or x[1] == y[1] for x in reached)}
        if new == reached:
            break
        reached = new
    check(len(reached) == len(roots) == 90, "root graph")
    bound = Fraction((1 + 9) * (len(roots) - 1), Q + 1)
    check(bound == Fraction(89, 101) < 1, "nonfree dimension")
    print("Group and classes OK. Common cube, S3, 90 root subgroups, bound", bound)


def identity(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def multiply(x, y):
    cols = list(zip(*y))
    return [[sum(a * b for a, b in zip(row, col)) for col in cols] for row in x]


def trace(x):
    return sum(row[i] for i, row in enumerate(x))


def matrix_powers(x):
    powers = [identity(len(x))]
    for _ in range(9):
        powers.append(multiply(powers[-1], x))
    check(powers[9] == powers[0] and powers[3] != powers[0], "matrix order nine")
    return powers


def cyclic_matrices():
    # F(y) = Phi_9(1+y), E(y) = Phi_3(1+y), coefficients in ascending order.
    f = [int(i == 0) + comb(3, i) + comb(6, i) for i in range(7)]
    check(f == [3, 9, 18, 21, 15, 6, 1], "Phi_9 expansion")
    # U has the basis v,...,y^5 v, y w, w-y^5 v, z.
    # V has the basis v,...,y^6 v, w, z.
    u, v = identity(9), identity(9)
    for i in range(5):
        u[i + 1][i] += 1
        v[i + 1][i] += 1
    u[6][5] += 1
    v[6][5] += 1
    for i, b in enumerate(f[:-1]):
        u[i][5] -= b
        u[i][7] += b
        v[i + 1][6] -= b
    for i in (5, 6, 7):
        u[i][6] -= 3
    j = identity(9)
    for i in range(6):
        j[i + 1][i] = 1
    for m in (u, v):
        check([[z % 3 for z in row] for row in m] == j, "common reduction J7+J1+J1")
    return u, v


def check_local_action():
    u, v = cyclic_matrices()
    up, vp = matrix_powers(u), matrix_powers(v)
    check([trace(x) for x in up[:9]] == [9] + [0] * 8, "U character")
    check([trace(x) for x in vp[:9]] == [9, 3, 3, 0, 3, 3, 0, 3, 3], "V character")
    pairs = list(product(range(9), range(3)))
    d = [[v[i][j] * (s == t) + (u[i][j] - v[i][j]) // 3
          for j, t in pairs] for i, s in pairs]
    dp = matrix_powers(d)
    # H elements are h^i r^e. On the rank-three module, r is minus reversal.
    hg = list(product(range(3), range(2)))

    def mul(x, y):
        i, e = x
        j, f = y
        return ((i + (-1)**e * j) % 3, (e + f) % 2)

    for x in hg:
        i, e = x
        op = [[(-1)**e * int(b == c and s == (i + (-1)**e * t) % 3)
               for c, t in pairs] for b, s in pairs]
        check(multiply(op, d) == multiply(d, op), "commutation with H")
        for j in range(1, 9):
            actual = trace(multiply(op, dp[j]))
            # On RH compare the fixed basis elements of L_x and L_x R_(h^-j).
            expected = sum(int(mul(x, y) == y) -
                           int(mul(mul(x, y), ((-j) % 3, 0)) == y) for y in hg)
            check(actual == expected, ("local character", x, j, actual, expected))
    print("Integral matrices OK. Two rank-9 actions, rank-27 action, 48 trace identities")


@lru_cache(maxsize=None)
def hist(mu, x):
    """Count distinct arrangements of mu by dot product with x modulo nine."""
    if not x:
        return (1,) + (0,) * 8
    out = [0] * 9
    for i, m in enumerate(mu):
        if i and mu[i - 1] == m:
            continue
        rest = hist(mu[:i] + mu[i + 1:], x[:-1])
        for j, count in enumerate(rest):
            out[(j + m * x[-1]) % 9] += count
    return tuple(out)


def independent_transforms():
    """Multiply ten linear forms, using base-11 digits for monomial exponents."""
    p, z = 1000000009, 995861416
    check(p > 6 * factorial(N) and all(p % j for j in range(2, isqrt(p) + 1)), "check prime")
    check(pow(z, 9, p) == 1 and pow(z, 3, p) != 1, "root in check field")
    digits = tuple(11**i for i in range(9))
    roots = tuple(pow(z, j, p) for j in range(9))

    def coefficients(x):
        table = {0: 1}
        for m in x:
            new = {}
            linear = [(digits[i], roots[(m * i) % 9]) for i in range(9)]
            for key, value in table.items():
                for delta, coeff in linear:
                    new[key + delta] = (new.get(key + delta, 0) + value * coeff) % p
            table = new
        return table

    # Independently specify the primitive and order-three exponent multisets.
    units = (1, 2, 4, 5, 7, 8)
    a = coefficients(units + (0,) * 4)
    b = coefficients(units + (3, 3, 6, 6))
    c = coefficients(units + (0, 0, 3, 6))
    cube = coefficients((0,) * 4 + (3,) * 3 + (6,) * 3)

    def compare(mu, w):
        key = sum(digits[i] for i in mu)
        for power_index, expected in [(1, a[key] + b[key] - c[key]), (3, cube[key])]:
            transform = sum(n * roots[(j * power_index) % 9] for j, n in enumerate(w))
            check((transform - expected) % p == 0, ("independent transform", mu, power_index))
    return compare


def check_weights():
    compare = independent_transforms()
    types, arrangements = 0, 0
    least = Fraction(1)
    witness = None
    zeros = [0] * 9
    total_hist = [[0] * 9 for _ in LABELS]
    # Translate one coordinate to zero and sort. Each resulting multiset
    # has the form (0, *tail). Translation does not affect any dot product.
    for tail in combinations_with_replacement(range(9), N - 1):
        mu = (0,) + tail
        types += 1
        count = factorial(N) // prod(factorial(c) for c in Counter(mu).values())
        arrangements += count
        rows = [hist(mu, x) for x in LABELS]
        for row, sums in zip(rows, total_hist):
            check(sum(row) == count, "multinomial")
            for j, h in enumerate(row):
                sums[j] += h
        w = tuple(i - j + k for i, j, k in zip(*rows))
        check(min(w) >= 0 and w[0] > 0, ("orbit inequality", mu, w))
        check(w[3] == w[6] and len({w[i] for i in (1, 2, 4, 5, 7, 8)}) == 1,
              "rational power symmetry")
        check(sum(w) == count, "total mass")
        compare(mu, w)
        # The three labels are coordinatewise equal modulo three.
        for residue in range(3):
            check(all(sum(row[residue::3]) == sum(w[residue::3]) for row in rows),
                  "common cube spectrum")
        for j, n in enumerate(w):
            zeros[j] += (n == 0)
        ratio = Fraction(w[0], count)
        if ratio < least:
            least, witness = ratio, (mu, w)
    check(types == comb(17, 8) == 24310 and arrangements == 9**10 - 8**10, "coverage")
    check(least == Fraction(23, 360), "fixed-space minimum")
    example = (0,) * 7 + (1, 3, 8)
    a, c, b = (hist(example, x) for x in LABELS)
    check(tuple(i - j + k for i, j, k in zip(a, c, b)) ==
          (46, 88, 88, 73, 88, 88, 73, 88, 88), "displayed minimum example")
    check(zeros == [0, 55, 55, 1, 55, 55, 1, 55, 55], "zero counts")
    # Independent aggregate check by adjoining coordinates in their original order.
    # Count all words, then remove words with no zero.
    def histogram(x, alphabet):
        row = [1] + [0] * 8
        for b in x:
            row = [sum(row[(i - b * a) % 9] for a in alphabet) for i in range(9)]
        return row
    for x, sums in zip(LABELS, total_hist):
        all_words = histogram(x, range(9))
        nonzero = histogram(x, range(1, 9))
        check(sums == [s - t for s, t in zip(all_words, nonzero)], "aggregate counts")
    print(f"Weight orbits OK. {types:,} multisets, {arrangements:,} arrangements, "
          f"{9 * types:,} signed counts")
    print("Minimum fixed fraction", least, "at", witness[0], "with counts", witness[1])
    print("Independent polynomial transforms agree for every multiset.")


if __name__ == "__main__":
    check_group()
    check_local_action()
    check_weights()
    print("All finite checks passed.")
