#!/usr/bin/env python3
"""Exact checks for Rational Conjugacy in Integral Group Rings at Each Finite Order.

Run with Python 3.8+ (also supports -O). The tests are self-contained.
If main.tex is alongside this script its printed order-four rows are checked
as well. No test enumerates the coefficients of a unit in the full group ring.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations_with_replacement, product
from math import comb, factorial, gcd, isqrt, prod
from pathlib import Path


def require(condition, message="Finite check failed"):
    """Keep every test active under Python optimization."""
    if not condition:
        raise AssertionError(message)


def order_nine():
    """SL_10(F_1009). Exponents modulo 9 and dense integer matrices."""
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

    check_group()
    check_local_action()
    check_weights()


# Dense matrices and list histograms for the uniform special linear family.
Q = Fraction


def zero(m, n):
    return [[0] * n for _ in range(m)]


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def diag(*blocks):
    n = sum(map(len, blocks))
    out = zero(n, n)
    k = 0
    for block in blocks:
        for i, row in enumerate(block):
            require(len(row) == len(block))
            out[k+i][k:k+len(row)] = row
        k += len(block)
    return out


def add(a, b, sign=1):
    require(len(a) == len(b) and len(a[0]) == len(b[0]))
    return [[x+sign*y for x, y in zip(r, s)] for r, s in zip(a, b)]


def sub(a, b):
    return add(a, b, -1)


def mul(a, b):
    require(len(a[0]) == len(b))
    c = zero(len(a), len(b[0]))
    rows = [[(j, z) for j, z in enumerate(row) if z] for row in b]
    for i, row in enumerate(a):
        for k, x in enumerate(row):
            if x:
                for j, z in rows[k]:
                    c[i][j] += x*z
    return c


def mm(a, *args):
    for b in args:
        a = mul(a, b)
    return a


def power(a, n):
    v = eye(len(a))
    while n:
        if n % 2:
            v = mul(v, a)
        n //= 2
        if n:
            a = mul(a, a)
    return v


def trace(a):
    return sum(r[i] for i, r in enumerate(a))


def rem(a, p):
    return [[x % p for x in r] for r in a]


def columns(vs):
    return [list(r) for r in zip(*vs)]


def shift(n, last):
    """Multiplication by y in the basis 1,y,...,y^(n-1)."""
    require(len(last) == n)
    a = zero(n, n)
    for i in range(1, n):
        a[i][i-1] = 1
    for i, z in enumerate(last):
        a[i][-1] = z
    return a


def one_plus(y):
    return add(eye(len(y)), y)


def prime(n):
    return n > 1 and all(n % d for d in range(2, isqrt(n)+1))


# The diagonal subgroup and the root estimate
A4 = (1, 2, 2, 3, 0, 0, 0)
C4 = (1, 2, 2, 3, 0, 2, 2)


def field_and_roots():
    q, z = 373, 104
    require(prime(q) and z*z % q == q-1)
    for a in (A4, C4):
        require(sum(a) % 4 == 0 and (a[0]-a[1]) % 4 == 3)
    require(tuple((y-x) % 4 for x, y in zip(A4, C4)) == (0, 0, 0, 0, 0, 2, 2))
    require(Counter(A4) != Counter(C4))
    require(all(2*(x-y) % 4 == 0 for x, y in zip(A4, C4)))
    roots = {(i, j) for i in range(7) for j in range(7) if i != j}
    seen, todo = {(0, 1)}, [(0, 1)]
    while todo:
        i, j = todo.pop()
        for r, s in roots - seen:
            if r == i or s == j:
                seen.add((r, s))
                todo.append((r, s))
    require(seen == roots and len(roots) == 42)
    # Traverse the dual plane under elementary determinant-one shears.
    seen, todo = {(1, 0)}, [(1, 0)]
    while todo:
        i, j = todo.pop()
        for v in (((i+j) % q, j), (i, (i+j) % q)):
            if v not in seen:
                seen.add(v)
                todo.append(v)
    require(len(seen) == q*q-1 and sum(i == 0 for i, j in seen) == q-1)
    require(all(len({i*pow(z, j, q) % q for j in range(4)}) == 4
               for i in range(1, q)))
    require(9*(len(roots)-1) == 369 < q+1)
    print("SL_7(F_373)  42 roots, 139128 nonzero plane weights, short-block bound 369/374")


@lru_cache(None)
def hist(mu, x):
    if not mu:
        return (1, 0, 0, 0)
    ans = [0]*4
    for m in set(mu):
        i = mu.index(m)
        for k, v in enumerate(hist(mu[:i]+mu[i+1:], x[:-1])):
            ans[(k+m*x[-1]) % 4] += v
    return tuple(ans)


def weights():
    table = defaultdict(lambda: [0]*4)
    for v in product(range(4), repeat=7):
        row = table[tuple(sorted(v))]
        for x, s in ((A4, 2), (C4, -1)):
            row[sum(i*j for i, j in zip(x, v)) % 4] += s
    require(len(table) == comb(10, 3) == 120)
    for mu in combinations_with_replacement(range(4), 7):
        r = table[mu]
        # Independent recurrence on the last coordinate.
        require(r == [2*x-y for x, y in zip(hist(mu, A4), hist(mu, C4))])
        require(sum(r) == factorial(7)//prod(factorial(t) for t in Counter(mu).values()))
        require(min(r) >= 0 and 21*r[0] >= 2*sum(r))
        canonical = tuple(sorted((i+sum(mu)) % 4 for i in mu))
        require(sum(canonical) % 4 == 0 and r == table[canonical])
    small = {mu: r for mu, r in table.items() if sum(mu) % 4 == 0}
    require(len(small) == 30 and sum(map(sum, small.values())) == 4**6)
    require([sum(r[i] == 0 for r in small.values()) for i in range(4)] == [0, 4, 3, 4])
    require(min(Q(r[0], sum(r)) for r in table.values()) == Q(2, 21))
    require(small[0, 0, 0, 0, 0, 1, 3] == [4, 10, 18, 10])
    print("Order 4 weights  16384 words, 120 multisets, 30 canonical rows, min W0/L = 2/21")
    return small


# Integral action at 2
def multiplicity_matrices():
    # Obtain y on D first in the relation basis v,yv,w,yw.
    y = [[0, -2, 0, 0], [1, -2, 0, 0], [0, 0, 0, 0], [0, 1, 1, -2]]
    # Columns v,yv,y^2v,w-yv and their inverse coordinates.
    change = columns([[1, 0, 0, 0], [0, 1, 0, 0], [-2, -2, 0, 1], [0, -1, 1, 0]])
    inv = [[1, 0, 0, 2], [0, 1, 1, 2], [0, 0, 0, 1], [0, 0, 1, 0]]
    require(mul(change, inv) == eye(4))
    d = mm(inv, y, change)
    require(d == [[0, 0, -4, 2], [1, 0, -6, 2], [0, 1, -4, 0], [0, 0, 0, 0]])
    require(power(one_plus(d), 4) == eye(4))
    # Two D copies and z0. New basis in the exact order used in the proof.
    m = eye(9)
    m[0][1] = m[0][5] = m[4][0] = m[8][0] = 1
    m[4][4] = m[8][8] = 0
    m[4][8] = m[8][4] = 1
    mi = eye(9)
    mi[0][1] = mi[0][5] = -1
    mi[4][4] = mi[8][8] = 0
    mi[4][8] = mi[8][4] = 1
    for j in (4, 8):
        mi[j][0] = -1
        mi[j][1] = mi[j][5] = 1
    require(mul(m, mi) == eye(9))
    core = one_plus(mm(mi, diag([[0]], d, d), m))
    z = diag(eye(3), one_plus(shift(2, [-2, -2])))
    u1 = diag(one_plus(shift(3, [-4, -6, -4])), [[-1]], z)
    u = diag([[1]], u1, u1)
    v = diag([[0]], zero(4, 4), z, zero(4, 4), z)
    idx = [0, 1, 2, 3, 4, 10, 11, 12, 13]
    for i, a in enumerate(idx):
        for j, b in enumerate(idx):
            v[a][b] = core[i][j]
    grade = [0]+[1]*9+[2]*9
    swap = [0]+list(range(10, 19))+list(range(1, 10))
    for i, j in product(range(19), repeat=2):
        require((v[i][j]-u[i][j]) % (4 if grade[i] == grade[j] else 2) == 0)
        require(v[i][j] == v[swap[i]][swap[j]])
        require(u[i][j] == u[swap[i]][swap[j]])
    for t, traces in ((u, [19, 3, 3, 3]), (v, [19, 7, 3, 7])):
        require(power(t, 4) == eye(19))
        require([trace(power(t, i)) for i in range(4)] == traces)
    return u, v, grade


def rotate(b, k=1):
    return 0 if not b else 1+(b-1+k) % 3


def hmul(x, y):
    b, i = x
    c, j = y
    return (b ^ rotate(c, i), (i+j) % 3)


def h_matrix(b, j):
    # 0 is the identity of V4. 1,2,3 fix the first, second, third axis.
    m = eye(7)
    for i in range(3):
        m[i+4][i+4] = 0
    for i in range(3):
        k = (i+j) % 3
        m[4+k][4+i] = 1 if b in (0, k+1) else -1
    return m


def root3(z, k):
    # z = a+b*omega, omega^2+omega+1=0.
    a, b = z
    return ((a, b), (-b, a-b), (b-a, -a))[k % 3]


def conj(z):
    a, b = z
    return a-b, -b


def action_on_lattice():
    u, v, grade = multiplicity_matrices()
    idx = range(19)
    # Each of the four positions in B carries coordinates
    # (x, a_1,...,a_9, b_1,...,b_9), with gamma_i=a_i+b_i*omega.
    def kernel(b, k):
        a = [(0, 0)]*19
        if k == 0:
            a[0] = (1, 0)
        else:
            j = (k-1) % 9+1
            a[j] = (1, 0) if k <= 9 else (0, 1)
            a[j+9] = conj(a[j])
        out = []
        for i in idx:
            s = t = 0
            for j in idx:
                diff = grade[i]-grade[j]
                if diff == 0:
                    factor = u[i][j] + (3 if b == 0 else -1)*v[i][j]
                    h, l = a[j]
                elif b == 0:
                    continue
                else:
                    factor = 2*v[i][j]
                    h, l = root3(a[j], (b-1)*diff)
                s += factor*h
                t += factor*l
            require(s % 4 == t % 4 == 0)
            out.append((s//4, t//4))
        require(out[0][1] == 0 and all(out[j+9] == conj(out[j]) for j in range(1, 10)))
        return [out[0][0]]+[x for x, y in out[1:10]]+[y for x, y in out[1:10]]

    blocks = [columns([kernel(b, k) for k in idx]) for b in range(4)]
    t = [sum((blocks[b ^ c][i] for c in range(4)), []) for b in range(4) for i in idx]
    r0 = eye(19)
    for i in range(1, 10):
        r0[i][i] = 0
        r0[i][i+9] = -1
        r0[i+9][i] = 1
        r0[i+9][i+9] = -1
    action = {}
    h = list(product(range(4), range(3)))
    for b, j in h:
        a = zero(76, 76)
        mat = power(r0, j)
        for c in range(4):
            dest = b ^ rotate(c, j)
            for i, row in enumerate(mat):
                a[19*dest+i][19*c:19*(c+1)] = row
        action[b, j] = a
        require(mul(t, a) == mul(a, t))
    for g, h1 in product(h, repeat=2):
        require(mul(action[g], action[h1]) == action[hmul(g, h1)])
        require(mul(h_matrix(*g), h_matrix(*h1)) == h_matrix(*hmul(g, h1)))
    require(len({str(h_matrix(*g)) for g in h}) == 12)
    a = diag(*[[[pow(104, x, 373)]] for x in A4])
    c = diag(*[[[pow(104, x, 373)]] for x in C4])
    require(rem(mul(a, h_matrix(1, 0)), 373) == c)
    require(all(mul(a, h_matrix(*g)) == mul(h_matrix(*g), a) for g in h))
    require(rem(power(a, 2), 373) == rem(power(c, 2), 373))
    require(len(t) == 76 and power(t, 4) == eye(76))
    # Check the graph traces by counting group basis vectors directly.
    for j in (1, 2, 3):
        tj = power(t, j)
        for s in h:
            left = trace(mul(action[s], tj))
            right = sum(2*(hmul(s, g) == g) -
                        (hmul(s, g) == hmul(g, (j % 2, 0))) for g in h)
            require(left == right)
    # Induction with the commuting a on the finite subgroup H x <a>.
    # On each of its four H-cosets the action is s_H*t^j if i == j,
    # and all four cosets move otherwise. Independently count fixed
    # points for each graph on the 48 group elements.
    small = list(product(h, range(4)))
    def kmul(x, y):
        return hmul(x[0], y[0]), (x[1]+y[1]) % 4
    for j in (1, 2, 3):
        tj = power(t, j)
        aj, cj = ((0, 0), j), ((j % 2, 0), j)
        for s in small:
            actual = 4*trace(mul(action[s[0]], tj)) if s[1] == j else 0
            expected = sum(2*(kmul(s, g) == kmul(g, aj)) -
                           (kmul(s, g) == kmul(g, cj)) for g in small)
            require(actual == expected)
    # The H-trivial top at 2 sees one line on the input H.
    aug = [[int(i % 19 == 0) for i in range(76)]]
    require(all(mul(aug, a) == aug for a in action.values()))
    require(mul(aug, t) == aug)
    require(trace(add(add(eye(76), action[0, 1]), action[0, 2])) == 3*(2+9*2))
    print("A4 x C4  integral 76 by 76 action, fourth power, 144 group products, 36 graph traces")
    print("Induction to H x <a>  144 traces at nonidentity external coordinates")


# Odd-prime construction
def poly(p):
    # Coefficients of Phi_{p^2}(1+y) and Phi_p(1+y), constant first.
    f = p*(p-1)
    big = [sum(comb(p*i, j) for i in range(p)) for j in range(f+1)]
    small = [comb(p, j+1) for j in range(p)]
    require(big[-1] == small[-1] == 1)
    require(not any(a % p for a in big[:-1]+small[:-1]))
    return big, small


def cyclic(poly):
    return one_plus(shift(len(poly)-1, [-k for k in poly[:-1]]))


def extension(big, small, j):
    f, d = len(big)-1, len(small)-1
    s = d-j
    y = diag(shift(f, [-k for k in big[:-1]]), shift(d, [-k for k in small[:-1]]))
    y[f+s][f-1] = 1
    # Chains in the long cyclic pair, first as natural basis columns, then reorder.
    c, ci = eye(f+d), eye(f+d)
    for i in range(s):
        c[f-s+i][f+i] = -1
        ci[f-s+i][f+i] = 1
    require(mul(c, ci) == eye(f+d))
    order = list(range(f))+list(range(f+s, f+d))+list(range(f, f+s))
    yn = mm(ci, y, c)
    t = one_plus([[yn[a][b] for b in order] for a in order])
    return t, [i for i in (f+j, s) if i]


def chains(p, first, all_powers=True):
    big, small = poly(p)
    n = p**2
    pieces = [(cyclic(big), [len(big)-1]), (eye(p), [1]*p)]
    if first:
        pieces.append((cyclic(small), [p-1]))
    pieces.extend(extension(big, small if first else [0]+small, j)
                  for j in range(1, p))
    lens, perm, off = [], [], 0
    ts = [0]*n
    for a, sizes in pieces:
        require(sum(sizes) == len(a))
        pos = 0
        for sz in sizes:
            lens.append(sz)
            perm.append((sz, list(range(off+pos, off+pos+sz))))
            pos += sz
        off += len(a)
        expected = diag(*(one_plus(shift(sz, [0]*sz)) for sz in sizes))
        require(rem(a, p) == expected)
        if all_powers:
            current = eye(len(a))
            for j in range(n):
                ts[j] += trace(current)
                current = mul(current, a)
            require(current == eye(len(a)))
    require(off == p**3)
    if all_powers:
        require(ts == [p**3]+[0 if first or j % p == 0 else p for j in range(1, n)])
    if p > 5:
        return sorted(lens), None, ts
    z = diag(*(a for a, _ in pieces))
    order = sum((i for size, i in sorted(perm)), [])
    return sorted(lens), [[z[i][j] for j in order] for i in order], ts


def affmul(g, h, p):
    a, b = g
    c, d = h
    return (a+b*c) % p, (b*d) % p


def odd(p, extended=False):
    require(prime(p) and p % 2)
    n = p*p
    N = 64*p**5
    require(N % n == 0 and (N//n)*n*(n-1)//2 % n == 0)
    scaled = 16*p**4*(Q(2, N)+Q(2*p, N-2))
    require(scaled == Q(1, 2) + Q(1, 2*p) + Q(1, N-2))
    require(scaled <= Q(31103, 46650) < 1)
    fields = {3: (6771776383, 1573601794),
              5: (5039974800551, 97311907831),
              7: (398014035225731, 11579205466843)}
    if p in fields:
        q, zeta = fields[p]
        require(prime(q) and q > (1+p**3)*N*(N-1) and (q-1) % n == 0)
        require(pow(zeta, n, q) == 1 != pow(zeta, p, q))
        base = [N//n]*n
        changed = base.copy()
        for i in range(1, p):
            changed[0] -= 1
            changed[p*i] += 1
        require(base != changed and min(changed) > 0)
        for counts in (base, changed):
            require(sum(counts) == N and sum(i*c for i,c in enumerate(counts)) % n == 0)
        require(all(sum(base[i::p]) == sum(changed[i::p]) for i in range(p)))
    require((1-3*Q(n-1, 4*n))/n >= Q(1, 4*n))
    full = p <= 7 or extended
    l1, u, tr_u = chains(p, True, full)
    l2, v, tr_v = chains(p, False, full)
    require(l1 == l2 and sum(l1) == p**3)
    if p <= 5:
        require(rem(u, p) == rem(v, p))
    if full:
        group = list(product(range(p), range(1, p)))
        squares = {i*i % p for i in range(1, p)}
        signs = {b: 1 if b in squares else -1 for b in range(1, p)}
        require(sum(signs.values()) == 0)
        for b, k in product(range(1, p), repeat=2):
            require(signs[b]*signs[k] == signs[b*k % p])
        for s in group:
            a, b = s
            fixes = sum((a+b*i) % p == i for i in range(p))
            for j in range(1, n):
                actual = signs[b]*(tr_u[j]+(fixes-1)*tr_v[j])
                graph = sum((affmul(s, g, p) == g) -
                            (affmul(s, g, p) == affmul(g, (j % p, 1), p))
                            for g in group)
                require(actual == graph)
    if p == 3:
        # Form the whole tensor action once, independently of its two traces.
        m = p**3
        D = [[v[i][j]*(a == b)+(u[i][j]-v[i][j])//p
              for j in range(m) for b in range(p)] for i in range(m) for a in range(p)]
        require(power(D, n) == eye(p*m))
        current = eye(p*m)
        for j in range(1, n):
            current = mul(current, D)
            for a, b in group:
                ix = [p*(l//p)+(a+b*(l % p)) % p for l in range(m*p)]
                require(all(current[ix[r]][ix[s]] == current[r][s]
                           for r in range(m*p) for s in range(m*p)))
                actual = signs[b]*sum(current[i][ix[i]] for i in range(p*m))
                require(actual == (0 if not j % p else (6 if (a, b) == (0, 1)
                                                         else -3 if b == 1 else 0)))
    what = "chains, orders, all traces" if full else "chains and reductions"
    print("Odd p = %d  rank %d, %s" % (p, p**3, what))


def swap_check():
    # A small balanced instance of the conditioning step, checked exactly.
    # Frequencies on Z/9 take values in Z[x]/(x^6+x^3+1).
    for k in range(1, 9):
        for d in (1, 2, 4, 5, 7, 8):
            def character(x):
                a = [0]*6
                j = (k*d*x) % 9
                if j < 6:
                    a[j] += 1
                else:
                    a[j-3] -= 1
                    a[j-6] -= 1
                return a
            balanced = list(range(9))*2
            changed = balanced[:]
            changed[0], changed[9] = 3, 6
            for xs in (balanced, changed):
                sums = [sum(v) for v in zip(*(character(x) for x in xs))]
                require(sums == ([0]*6 if xs == balanced else
                                [x+y-2*z for x, y, z in
                                 zip(character(3), character(6), character(0))]))
                for a in range(18):
                    for b in range(a):
                        counts = Counter(xs)
                        counts[xs[a]] -= 1
                        counts[xs[b]] -= 1
                        require(sum(abs(counts[i]-2) for i in range(9)) <= 6)
    print("Swap estimate  all 48 frequency and unit-difference pairs modulo 9")


# A rational test of the two-corner factorization and CRT, in M_4(Q)
def four(a, b, c, d):
    return [x+y for x, y in zip(a, b)]+[x+y for x, y in zip(c, d)]


def det2(a):
    return a[0][0]*a[1][1]-a[0][1]*a[1][0]


def inv2(a):
    r, s = a[0]
    t, u = a[1]
    f = Q(1)/det2(a)
    return [[u*f, -s*f], [-t*f, r*f]]


def shear_word(a, b, c, d):
    I, O = eye(2), zero(2, 2)

    def lo(k):
        return four(O, O, k, O)

    def hi(k):
        return four(O, k, O, O)

    w = O if det2(d) else I
    C, D = add(c, mul(w, a)), add(d, mul(w, b))
    require(det2(D))
    g = sub(a, mm(b, inv2(D), C))
    word = [lo(sub(O, w)), hi(mul(b, inv2(D))), lo(mul(C, inv2(g)))]
    # Two column updates for D-I, with a grid detour if needed.
    def at(u, v):
        return add(I, mul(sub(D, I), [[u, 0], [0, v]]))

    for u, v in product(range(11), repeat=2):
        path = [(0, 0), (u, 0), (u, v), (1, v), (1, 1)]
        if all(det2(at(*s)) for s in path):
            break
    else:
        raise AssertionError("singular grid")
    for i in reversed(range(4)):
        cur = at(*path[i])
        x = sub(at(*path[i+1]), cur)
        y = inv2(cur)
        d1 = add(I, mul(x, y))
        s = inv2(d1)
        factors = [hi(sub(O, mul(y, s))), lo(x), hi(y), lo(sub(O, mul(s, x)))]
        require(mm(eye(4), *map(one_plus, factors)) == diag(sub(I, mm(y, s, x)), d1))
        word.extend(factors)
    original = four(a, b, c, d)
    ratio = mul(mm(eye(4), *(sub(eye(4), t) for t in reversed(word))), original)
    require(ratio == diag([r[:2] for r in ratio[:2]], I))
    require(det2([r[:2] for r in ratio[:2]]))
    return word


def val(z, p):
    if not z:
        return 10**6
    q = Q(z)
    m, n = q.numerator, q.denominator
    v = 0
    while m % p == 0:
        m //= p
        v += 1
    while n % p == 0:
        n //= p
        v -= 1
    return v


def conjugate(word, a):
    L = eye(len(a))
    R = eye(len(a))
    for t in word:
        require(mul(t, t) == zero(len(a), len(a)))
        L = mul(L, one_plus(t))
        R = mul(sub(eye(len(a)), t), R)
    require(mul(L, R) == eye(len(a)))
    return mm(L, a, R)


def patching():
    I, O = eye(2), zero(2, 2)
    a = diag(I, [[0, -6], [Q(1, 6), 0]])
    require(power(a, 4) == eye(4))
    primes = (2, 3)
    # The first local word needs a pivot. The second has a singular first
    # column replacement on the direct path from I to the desired D.
    local = {2: shear_word(O, [[Q(1, 2), 0], [0, 1]], I, O),
             3: shear_word(I, O, [[1, 2], [0, 1]], [[0, 1], [Q(1, 3), 0]])}
    targets = {p: conjugate(local[p], a) for p in primes}
    for p, t in targets.items():
        require(all(val(x, p) >= 0 for row in t for x in row))
        require(min(val(x, p) for row in a for x in row) < 0)
    words = [(p, t) for p in primes for t in local[p]]
    h = len(words)
    b, k, modulus = {}, {}, {}
    for p in primes:
        c = val(4*6, p)
        b[p] = max([0]+[-val(x, p) for t in local[p] for row in t for x in row])
        k[p] = 3*c+2*h*(b[p]+2*c)+1
        modulus[p] = p**(k[p]+b[p])
    M = prod(p**b[p] for p in primes)
    mod = prod(modulus.values())

    def approximate(p, z):
        m = modulus[p]
        z = Q(z)*M
        v = z.numerator*pow(z.denominator, -1, m) % m
        u = v*(mod//m)*pow(mod//m, -1, m) % mod
        return Q(u, M)

    global_word = []
    for p, t in words:
        r = [[approximate(p, x) for x in row] for row in t]
        for other in primes:
            require(all(val(r[i][j]-(t[i][j] if other == p else 0), other) >= k[other]
                       for i, j in product(range(4), repeat=2)))
        global_word.append(r)
    res = conjugate(global_word, a)
    require(all(Q(x).denominator == 1 for row in res for x in row))
    require(power(res, 4) == eye(4) and power(res, 2) != eye(4))
    for p in primes:
        require(all(val(x, p) > 0 for row in sub(res, targets[p]) for x in row))
    print("Patching  two rational local words, full-corner identities, CRT, integral order 4")


def printed_rows(rows):
    """The normalized table in the paper, keyed by the seven-digit word."""
    source = Path(__file__).with_name("main.tex")
    if not source.exists():
        print("No sibling main.tex. Skipping only the transcription comparison.")
        return
    body = source.read_text(encoding="utf-8").split("% begin weight rows\n")[1]
    data = body.split("% end weight rows")[0]
    printed = {}
    for line in data.strip().splitlines():
        fields = [s.strip() for s in line.rstrip("\\").split("&")]
        require(len(fields) == 10)
        for offset in (0, 5):
            word = tuple(map(int, fields[offset]))
            require(len(word) == 7 and word not in printed)
            printed[word] = list(map(int, fields[offset+1:offset+5]))
    require(printed == rows, "The printed order-four table differs from the counts")
    print("All 30 normalized rows agree with main.tex.")


def check_orbit_blocks(p, top):
    """On one complement character test the cyclic norm before and after
    adjoining n slots for a full orbit. No simple SL_N-module is assumed."""
    n, r = p*p, len(top)
    require(r == 1 + (8 if p == 2 else p**3))
    t = rem(top, p)
    # On H alone the norm is zero. On n slots the cyclic shift with
    # transition t has norm columns (x,tx,...,t^(n-1)x) for slot zero.
    # The identity first block proves independence. Any other slot gives
    # these columns precomposed with a power of t.
    cols = [eye(r)]
    for _ in range(1, n):
        cols.append(rem(mul(t, cols[-1]), p))
    require(rem(mul(t, cols[-1]), p) == eye(r))
    require(all(sum(c[i][j] for c in cols) % p == 0
               for i in range(r) for j in range(r)))
    require(cols[0] == eye(r))
    for i in range(n):
        require(rem(mul(cols[i], cols[-i % n]), p) == eye(r))
    required = r - 1
    require(n*r - n*required == n)
    print(f"p={p}: cyclic norm ranks 0 on the input and {r} on a full orbit,"
          f" {required} blocks required there")


def binary_projector(p):
    """Exact multiplication in Q[C], in the group basis (1,r_-)."""
    C = (1, p-1)
    require(len(set(C)) == 2 and p % 2 == 1)

    def times(x, y):
        out = [Fraction(0), Fraction(0)]
        for i, j in product(range(2), repeat=2):
            out[C.index(C[i]*C[j] % p)] += x[i]*y[j]
        return tuple(out)

    # e = (1 - r_-)/2, where r_- is a basis element, not a coefficient.
    e = (Fraction(1, len(C)), Fraction(-1, len(C)))
    require(e == (Fraction(1, 2), Fraction(-1, 2)))
    require(times(e, e) == e)
    require(sum(e) == 0 and times((0, 1), e) == tuple(-c for c in e))
    reduced = tuple(c.numerator*pow(c.denominator, -1, p) % p for c in e)
    require(tuple(c % p for c in times(reduced, reduced)) == reduced)
    n, D, M = p*p, (p-2)*p*p, 2**(p*(p-1))
    # Ranks in units of |G| for the induced terms. No group enumeration.
    ge = Fraction(1, len(C))
    rank_W = p
    rank_B0 = rank_W*D
    rank_Y = Fraction(rank_B0, p*len(C))
    rank_B1 = 1 + rank_Y
    rank_C1 = (p-2)*n*ge
    require(ge == Fraction(1, 2))
    require(rank_Y == D*ge == rank_C1 and rank_B1 - rank_C1 == 1)
    require(M > 1+D and M > 1+n*((p-1)//2))
    print(f"p={p}: binary e=(1-r_-)/2, e^2=e over Q and modulo p")


def solvable():
    """Height three. Sparse integer matrices stored by columns."""
    def identity(n):
        return tuple({i: 1} for i in range(n))

    def add(v, w, c=1):
        z = v.copy()
        for i, a in w.items():
            z[i] = z.get(i, 0) + c * a
            if not z[i]:
                del z[i]
        return z

    def apply(mat, v):
        z = {}
        for j, a in v.items():
            for i, b in mat[j].items():
                z[i] = z.get(i, 0) + a * b
        return {i: b for i, b in z.items() if b}

    def multiply(left, right):
        return tuple(apply(left, col) for col in right)

    def trace(mat):
        return sum(col.get(i, 0) for i, col in enumerate(mat))

    def reduction(mat, p):
        return tuple({i: a % p for i, a in col.items() if a % p} for col in mat)

    def polynomial(p, step):
        # Coefficients, low to high, of sum (1+y)^(step*i).
        return [sum(comb(step * i, j) for i in range(p))
                for j in range(step * (p - 1) + 1)]

    def block(p, kind, s):
        """Return the 1+y action in the monic basis, and chains for its reduction."""
        E, F = polynomial(p, 1), polynomial(p, p)
        J = {'E': E, 'yE': [0] + E, 'y': [0, 1]}[kind]
        N, b = len(F) - 1, len(J) - 1
        require(1 <= s <= b and N == p * (p - 1))
        for poly in F, J:
            require(poly[-1] == 1 and all(a % p == 0 for a in poly[:-1]))
        B = identity(N + b)
        y = list(B[1:N]) + [{i: -a for i, a in enumerate(F[:-1]) if a}]
        y[-1][N + b - s] = 1
        y.extend(B[N + 1:])
        y.append({N + i: -a for i, a in enumerate(J[:-1]) if a})
        mat = tuple(add(col, basis) for col, basis in zip(y, B))
        tail = b - s
        long_chain = B[:N] + B[N + tail:]
        short_chain = tuple(add(B[N + i], B[N - tail + i], -1) for i in range(tail))
        return mat, [ch for ch in (long_chain, short_chain) if ch]

    def assemble(p, which):
        if which == 'P':
            spec = [('E', s) for s in range(1, p - 1)]
            lines = p - 2
        else:
            require(which == 'Q')
            spec = [('y', 1)] + [('yE', s) for s in range(2, p - 1)]
            lines = p - 1
        raw, chains = [], []
        for kind, s in spec:
            mat, pieces = block(p, kind, s)
            offset = len(raw)

            def shift(v):
                return {i + offset: a for i, a in v.items()}

            raw.extend(shift(v) for v in mat)
            chains.extend(tuple(shift(v) for v in ch) for ch in pieces)
        for _ in range(lines):
            unit = {len(raw): 1}
            raw.append(unit)
            chains.append((unit,))

        chains.sort(key=len, reverse=True)
        basis = tuple(col for ch in chains for col in ch)
        D = len(raw)
        require(len(basis) == D == (p - 2) * p * p)
        pos = {next(i for i, a in v.items() if a == 1): j
               for j, v in enumerate(basis)}
        require(sorted(pos) == list(range(D)))
        inverse = []
        for i in range(D):
            col = {pos[i]: 1}
            for k, a in basis[pos[i]].items():
                if k != i:
                    col[pos[k]] = -a
            inverse.append(col)
        require(multiply(basis, inverse) == multiply(inverse, basis) == identity(D))
        mat = multiply(inverse, multiply(raw, basis))
        expected = []
        for ch in chains:
            for j in range(len(ch)):
                i = len(expected)
                expected.append({i: 1, i + 1: 1} if j + 1 < len(ch) else {i: 1})
        require(reduction(mat, p) == tuple(expected))
        return mat, tuple(map(len, chains))

    def cyclic(p):
        P, lengths = assemble(p, 'P')
        Q, other = assemble(p, 'Q')
        require(lengths == other and reduction(P, p) == reduction(Q, p))
        n, D = p * p, len(P)
        require((p - 1) ** (p * (p - 1)) > D + 1)
        U = W = identity(D)
        for j in range(1, n + 1):
            U, W = multiply(P, U), multiply(Q, W)
            require(trace(U) == (D if j == n else 0))
            require(trace(W) == (D if j == n else p if j % p else 0))
        require(U == W == identity(D))
        print(f'p={p}: rank {D}, common chain lengths {lengths}, '
              f'all {n} powers and both traces OK')
        return P, Q

    def affine_check(P, Q):
        """For p=3 build the entire 27-dimensional correction over the integers."""
        p, D = 3, len(P)
        T = []
        for i in range(D):
            diff = add(P[i], Q[i], -1)
            require(all(a % p == 0 for a in diff.values()))
            common = {p * j + y: a // p for j, a in diff.items() for y in range(p)}
            for x in range(p):
                T.append(add(common, {p * j + x: a for j, a in Q[i].items()}))
        powers = [identity(p * D)]
        for _ in range(p * p):
            powers.append(multiply(T, powers[-1]))
        require(powers[9] == powers[0] and powers[3] != powers[0])
        H = list(product(range(p), (1, -1)))

        def compose(g, f):
            return ((g[0] + g[1] * f[0]) % p, g[1] * f[1])

        checks = 0
        for g in H:
            shift, scale = g
            W = tuple({p * i + (shift + scale * x) % p: scale}
                      for i in range(D) for x in range(p))
            require(multiply(T, W) == multiply(W, T))
            for j in range(1, 9):
                # Direct fixed-point counts for the two H-graphs.
                pos = sum(compose(g, y) == y for y in H)
                neg = sum(compose(g, y) == compose(y, (j % p, 1)) for y in H)
                require(trace(multiply(W, powers[j])) == pos - neg)
                checks += 1
        print(f'p=3: integral correction rank {p*D}, {checks} affine trace comparisons OK')

    def parity(x):
        return bin(x).count('1') % 2

    def action9(i):
        # X^6 = X^3 + 1 over F_2, lowest bit is the constant coefficient.
        return ((i << 1) & 63) ^ (9 if i & 32 else 0)

    def iterate(f, k, x):
        for _ in range(k):
            x = f(x)
        return x

    def orbits(perm):
        unseen, sizes = set(range(len(perm))), Counter()
        while unseen:
            start = min(unseen)
            x, size = start, 0
            while x in unseen:
                unseen.remove(x)
                x = perm[x]
                size += 1
            require(x == start)
            sizes[size] += 1
        return dict(sizes)

    def group9():
        """Exact group checks on K and on the generators acting on V for p=3."""
        L = range(64)
        A = list(map(action9, L))
        require(sorted(A) == list(L) and orbits(A) == {1: 1, 9: 7})
        inv = [A.index(i) for i in L]
        dual = [sum(parity(f & inv[1 << j]) << j for j in range(6)) for f in L]
        require(orbits(dual) == {1: 1, 9: 7})
        for i, j in product(L, repeat=2):
            require(A[i ^ j] == A[i] ^ A[j])
            require(parity(i & j) == parity(A[i] & dual[j]))
        # (v,a^j)(w,a^k)=(v+a^j w,a^(j+k)). V represented by 64-tuples.
        zero = (0,) * 64
        h = (1,) + (0,) * 63
        a, c = (zero, 1), (h, 1)

        def semimul(b, d):
            v, j = b
            w, k = d
            return tuple((v[i] + w[iterate(inv.__getitem__, j, i)]) % 3
                         for i in L), (j + k) % 9

        aj = cj = (zero, 0)
        for j in range(1, 10):
            aj, cj = semimul(aj, a), semimul(cj, c)
            require((aj == cj) == (j % 3 == 0))
            require((aj == (zero, 0)) == (cj == (zero, 0)) == (j == 9))
            # Every column of 1-a^j has zero coordinate at index 0.
            require(all((i == 0) == (iterate(action9, j, i) == 0) for i in L))
            require(cj[0][0] == j % 3)

        def mul(g, k):
            z, x, f = g
            w, y, b = k
            return z ^ w ^ parity(f & y), x ^ y, f ^ b

        def inverse(g):
            z, x, f = g
            return z ^ parity(f & x), x, f

        def auto(g):
            z, x, f = g
            return z, A[x], dual[f]

        K = list(product(range(2), L, L))
        require(len(K) == 8192 and len({auto(k) for k in K}) == len(K))
        generators = [(1, 0, 0)] + [(0, 1 << j, 0) for j in range(6)]
        generators += [(0, 0, 1 << j) for j in range(6)]
        # The six basis indices determine the linear permutation part.
        # For ka^j, the image of v_0 gives z,x. The remaining six images
        # determine j and f, so the action on V is faithful.
        indices = tuple(1 << j for j in range(6))
        parts = {tuple(iterate(action9, j, i) for i in indices) for j in range(9)}
        require(len(parts) == 9)
        for basis in parts:
            require(len({tuple(parity(f & i) for i in basis) for f in L}) == len(L))
        # For p=3 the central scalar acts as -1 on V, so [C,V] = V.
        require({(-x - x) % 3 for x in range(3)} == {0, 1, 2})
        fibres, central, forms = Counter(), [], set()
        commutators, derived_image = set(), set()
        for k in K:
            require(mul(inverse(k), k) == (0, 0, 0))
            require(iterate(auto, 9, k) == k)
            if auto(k) == k:
                central.append(k)
            # [a,K] maps onto K/C, and the cyclic action there is faithful.
            derived_image.add(mul(inverse(k), auto(k))[1:])
            dif = mul(inverse(k), iterate(auto, 3, k))
            fibres[dif[1:]] += 1
            form = []
            for g in generators:
                require(auto(mul(k, g)) == mul(auto(k), auto(g)))
                comm = mul(mul(k, g), inverse(mul(g, k)))
                require(comm[1:] == (0, 0))
                commutators.add(comm)
                form.append(comm[0])
            forms.add(tuple(form))
        require(central == [(0, 0, 0), (1, 0, 0)])
        require(commutators == set(central))
        require(derived_image == set(product(L, L)))
        require(all(any(iterate(auto, j, g)[1:] != g[1:] for g in generators)
                   for j in range(1, 9)))
        require(len(fibres) == len(forms) == 64 ** 2 and set(fibres.values()) == {2})
        require(len(K) * 9 * 3**64 == 2**13 * 3**66)
        # Bound on weight fraction and both strict inequalities after clearing denominators.
        require(2 * 64 * 64 == len(K) and 64 - 1 - 9 > 0 and 1 + 9 < 64)
        print('p=3: faithful action, [K,K]=C and [a,K]C=K for the height-three example')
        print('p=3: K of size 8192, 4096 commutator forms, '
              '4096 fibres of size two, classes and powers OK')

        # The K-orbit of the first coordinate weight consists of ±coordinate weights.
        # It attains the bound: 2 fixed weights and 14 free cycles of length nine.
        weights = {(x, (-1)**z) for z, x, f in K}
        require(len(weights) == 128)
        fixed = [(x, s) for x, s in weights if iterate(action9, 3, x) == x]
        require(sorted(fixed) == [(0, -1), (0, 1)])
        free = (len(weights) - len(fixed)) // 9
        require(free == 14)
        ma = [free] * 9
        mc = [free] * 9
        for _, sign in fixed:
            ma[0] += 1
            mc[3 * sign % 9] += 1
        row = [2 * b - d for b, d in zip(ma, mc)]
        require(row == [18, 14, 14, 13, 14, 14, 13, 14, 14])
        require(sum(row) == len(weights))
        print('p=3: sample 128-weight action, signed multiplicities', row)

    def affine_families(p):
        """Graph counts in both versions, independently of the cyclic matrix check."""
        n, s = p * p, (p - 1) // 2
        M = 2 ** (p * (p - 1))
        D = (p - 2) * n
        require(M > 1 + max(D, s * n))
        for b in (1, 2, 1000):
            l = 1
            while M**l <= 1 + b * max(D, s * n):
                l += 1
            require(M**l > 1 + b * D and M**l > 1 + b * s * n)
            require((1 + b * s) - b * s == 1)
        for scalars in (range(1, p), (1, p - 1)):
            H = list(product(range(p), scalars))
            reps = list(range(1, (p - 1) // len(scalars) + 1))
            sets = [{a * i % p for a in scalars} for i in reps]
            require(set.union(*sets) == set(range(1, p)))
            require(sum(map(len, sets)) == p - 1)
            for j in range(1, n):
                for u, a in H:
                    # g y = y h^(ij) for y=(v,c), g=(u,a).
                    def graph(i):
                        return sum(a * c % p == c and
                                   (u + a * v - v - c * i * j) % p == 0
                                   for v, c in H)

                    signed = len(reps) * graph(0) - sum(graph(i) for i in reps)
                    fixed = sum((u + a * x) % p == x for x in range(p))
                    # If the twist might be nontrivial its multiplier is zero.
                    affine_trace = (p if j % p else 0) * (fixed - 1)
                    require(a == 1 or affine_trace == 0)
                    require(signed == affine_trace)
        print(f'p={p}: all affine graph counts (full and binary scalar groups) OK')

    def mod_rank(cols, p):
        pivots = {}
        for col in cols:
            v = {i: a % p for i, a in col.items() if a % p}
            while v:
                i = min(v)
                if i not in pivots:
                    c = pow(v[i], -1, p)
                    pivots[i] = {j: a * c % p for j, a in v.items()}
                    break
                tmp = add(v, pivots[i], -v[i])
                v = {j: a % p for j, a in tmp.items() if a % p}
        return len(pivots)

    def split_example(P):
        """The full 640-dimensional multiplicity space on the natural module at 3."""
        # h is trivial in this representation. On the H-Hom, evaluation on e
        # contracts the p translated basis vectors to the same vector, so
        # precomposition by T_0^{-1} acts through the transpose of P^{-1}.
        inverse = identity(len(P))
        for _ in range(8):
            inverse = reduction(multiply(P, inverse), 3)
        dual = tuple({i: col[j] for i, col in enumerate(inverse) if j in col}
                     for j in range(len(P)))
        t = [{action9(i): 1} for i in range(64)]
        t.extend({64 + 64 * r + action9(i): a for r, a in col.items()}
                 for col in dual for i in range(64))
        require(len(t) == 640)
        nil = reduction([add(v, e, -1) for v, e in zip(t, identity(len(t)))], 3)
        power = identity(len(t))
        ranks = [len(t)]
        for _ in range(9):
            power = reduction(multiply(nil, power), 3)
            ranks.append(mod_rank(power, 3))
        require(ranks[-1] == 0)
        ranks.append(0)
        jordan = {r: ranks[r-1] - 2 * ranks[r] + ranks[r+1] for r in range(1, 10)}
        jordan = {r: c for r, c in jordan.items() if c}
        require(jordan == {1: 3, 7: 1, 9: 70})
        require(jordan[9] >= 64 and len(t) - 9 * 64 == 64)
        print('p=3: natural module at 3, Jordan blocks by length', jordan)

    group9()
    for p in (3, 5, 7):
        binary_projector(p)
        P, Q = cyclic(p)
        affine_families(p)
        if p == 3:
            affine_check(P, Q)
            split_example(P)


def solvable_four():
    """The two counts used at order four in the solvable group."""
    # Pair F_4^9 with its additive dual by the absolute trace of the dot
    # product. Encode a nonzero coordinate xi^j by j+1, and zero by 0.
    idx = list(product(range(3), repeat=2))
    pos = {v: i for i, v in enumerate(idx)}
    a = tuple(pos[-y % 3, x] for x, y in idx)
    a2 = tuple(a[i] for i in a)
    require(a2 == tuple(pos[-x % 3, -y % 3] for x, y in idx))
    require([i for i in range(9) if a2[i] == i] == [0])

    # All contragredient monomial operators in K. Each pair encodes
    # the destination and inverse scalar for one input coordinate.
    ops = []
    for (x, y), (f, g), z in product(idx, idx, range(3)):
        ops.append(tuple((pos[(i+x) % 3, (j+y) % 3], (-z-f*i-g*j) % 3)
                         for i, j in idx))
    require(len(set(ops)) == 3**5)
    require(4**9 * len(ops) * 4 == 2**20 * 3**5)
    # Precompute each two-bit digit's contribution to the packed image.
    digit = [[(0,) + tuple(((v+shift) % 3 + 1) << (2*i) for v in range(3))
              for i, shift in op] for op in ops]
    seen = bytearray(4**9)
    n_orbits = n_fixed = 0
    peak = Fraction(0)
    for code in range(1, 4**9):
        if seen[code]:
            continue
        v = tuple((code >> (2*i)) & 3 for i in range(9))
        orbit = {sum(row[b] for row, b in zip(op, v)) for op in digit}
        require(code in orbit and len(orbit) in (27, 81, 243))
        fixed = 0
        for w in orbit:
            require(not seen[w])
            seen[w] = 1
            fixed += all((((w >> (2*i)) ^ (w >> (2*a2[i]))) & 3) == 0
                         for i in range(9) if i < a2[i])
        n_fixed += fixed
        n_orbits += 1
        peak = max(peak, Fraction(fixed, len(orbit)))
    require(sum(seen) == 4**9 - 1 and n_fixed == 4**5 - 1)
    require(n_orbits == 1141 and peak == Fraction(1, 9))
    print(f"Solvable order 4: {sum(seen)} nonzero weights, {n_orbits} K-orbits,"
          f" {n_fixed} fixed by the square, maximum fraction {peak}")

    # The two faithful central characters have identical multiplicity
    # matrices. On the nine-dimensional monomial module, t acts on Hom
    # by the index permutation tensored with the inverse transpose of U1.
    u, _, _ = multiplicity_matrices()
    u1 = [row[1:10] for row in u[1:10]]
    dual = rem(columns(power(u1, 3)), 2)
    action = [[int(a[j] == i) * dual[r][s] for j, s in product(range(9), repeat=2)]
              for i, r in product(range(9), repeat=2)]
    require(rem(power(action, 4), 2) == eye(81))

    def binary_rank(matrix):
        pivots = {}
        for row in matrix:
            v = sum((b & 1) << i for i, b in enumerate(row))
            while v:
                j = v.bit_length() - 1
                if j not in pivots:
                    pivots[j] = v
                    break
                v ^= pivots[j]
        return len(pivots)

    nil = rem(sub(action, eye(81)), 2)
    ranks = [binary_rank(power(nil, j)) for j in range(5)]
    require(ranks == [81, 57, 37, 18, 0])
    require(81 - 4*ranks[3] == 9 and ranks[3] == 8*9//4)
    print("Solvable order 4: ranks", ranks, "18 full blocks required and obtained")


def linear_dimension():
    """Exact histograms for the shorter lists, independent of the matching bound."""
    def test(modulus, a, c, exceptions):
        @lru_cache(None)
        def counts(weights, labels):
            if not labels:
                return (1,) + (0,)*(modulus-1)
            row = [0]*modulus
            # One distinct value at a time in the last position, as in Section 7.
            for i, x in enumerate(weights):
                if i and weights[i-1] == x:
                    continue
                child = counts(weights[:i]+weights[i+1:], labels[:-1])
                for j, y in enumerate(child):
                    row[(j+x*labels[-1]) % modulus] += y
            return tuple(row)

        require(len(a) == len(c) and sum(a) % modulus == sum(c) % modulus == 0)
        worst = Fraction(1)
        vanishing = set()
        checked = 0
        # Translation preserves both dot products, so one zero suffices.
        for tail in combinations_with_replacement(range(modulus), len(a)-1):
            weights = (0,) + tail
            row = [2*x-y for x, y in zip(counts(weights, a), counts(weights, c))]
            require(min(row) >= 0, ("negative", weights, row))
            if row[0] == 0:
                vanishing.add(weights)
            if modulus in (3, 5, 7):
                require(len(set(row[1:])) == 1)
                if max(Counter(weights).values()) <= len(weights)-2:
                    require(row[1] > 0)
            mass = factorial(len(a))//prod(factorial(v) for v in Counter(weights).values())
            require(sum(row) == mass)
            worst = min(worst, Fraction(row[0], mass))
            checked += 1
        require(checked == comb(len(a)+modulus-2, modulus-1))
        require(vanishing == exceptions)
        counts.cache_clear()
        print(f"Modulus {modulus}, length {len(a)}: {checked} multisets containing zero,"
              f" minimum signed mass at zero {worst}")
        return worst

    for p, low in [(3, Fraction(0)), (5, Fraction(2, 21)), (7, Fraction(76, 715))]:
        d = tuple(range(p))
        bad = {(0, 0, 1, 1, 2, 2)} if p == 3 else set()
        require(test(p, d+(0,)*p, d+d, bad) == low)
    a = (1, 8, 0, 3, 6, 0, 0, 0)
    c = (1, 8, 0, 3, 6, 0, 3, 6)
    require(test(9, a, c, set()) == Fraction(1, 70))

    # Check crossing probabilities from the matching formula at small primes.
    def matchings(n):
        return prod(range(n-1, 0, -2))

    for p in (5, 7, 11, 13, 17, 19, 23):
        for m in range(4, p+1):
            counts = [comb(m, i)*comb(2*p-m, i)*factorial(i) *
                      matchings(m-i)*matchings(2*p-m-i) if (m-i) % 2 == 0 else 0
                      for i in range(m+1)]
            den = matchings(2*p)
            require(sum(counts) == den)
            if (p, m) == (5, 4):
                require([Fraction(counts[i], den) for i in (0, 2)] ==
                        [Fraction(3, 63), Fraction(36, 63)])
            else:
                require(Fraction(5*counts[0]+counts[1]+counts[2], den)
                        < Fraction(2*p-5, 2*p-1))
    print("Matching probabilities checked for primes 5 through 23")


def mixed_cosets():
    """Test the order-eight permutation argument on labels in C4 x C2.

    Only the powers and conjugacy of the labels are used. The signed row
    is formal here, with no torsion unit asserted in the abelian group.
    """
    def add(x, y):
        return ((x[0]+y[0]) % 4, (x[1]+y[1]) % 2)

    def mul(u, v):
        x, y, i, j = u
        r, s, k, l = v
        if i:
            r, s = s, r
        return add(x, r), add(y, s), i ^ k, (j+l) % 8

    zero, a, c = (0, 0), (1, 0), (1, 1)
    one = zero, zero, 0, 0
    x = a, zero, 1, 1
    xp = c, zero, 1, 1
    y = a, c, 0, 2
    h = [one]
    for _ in range(3):
        h.append(mul(h[-1], y))
    require(len(set(h)) == 4 and mul(h[-1], y) == one)
    labels = list(product(range(4), range(2)))
    coset, reps = {}, []
    for g in product(labels, labels, range(2), range(8)):
        if g not in coset:
            for v in h:
                gv = mul(g, v)
                require(gv not in coset)
                coset[gv] = len(reps)
            reps.append(g)
    require(len(reps) == 256 and len(coset) == 1024)

    def cycles(g):
        perm = [coset[mul(g, w)] for w in reps]
        require(sorted(perm) == list(range(len(reps))))
        visited = set()
        sizes = []
        for i in range(len(perm)):
            if i in visited:
                continue
            j, length = i, 0
            while j not in visited:
                visited.add(j)
                j, length = perm[j], length+1
            require(i == j)
            sizes.append(length)
        return tuple(sorted(sizes))

    require(cycles(x) == cycles(xp))
    baseline = cycles(mul(x, x))
    mixed = cycles(y)
    require(len(mixed) > len(baseline) and cycles(mul(xp, xp)) == baseline)
    row = Counter()
    for (g, i), (v, j) in product([(a, 2), (c, -1)], repeat=2):
        row[cycles((g, v, 0, 2))] += i*j
    require(dict(row) == {baseline: 5, mixed: -4})
    print("Order 8 coset test: 256 points, cycle counts",
          len(baseline), len(mixed), "and signed masses 5, -4")


def main():
    print("[1/5] Order 9 in SL_10(F_1009)")
    order_nine()
    print("[2/5] Order 4 in SL_7(F_373)")
    field_and_roots()
    printed_rows(weights())
    action_on_lattice()
    u, _, _ = multiplicity_matrices()
    check_orbit_blocks(2, [row[1:10] for row in u[1:10]])
    print("[3/5] Odd prime squares in special linear groups")
    for p in (3, 5, 7, 11):
        odd(p, extended=True)
        if p <= 5:
            _, u, _ = chains(p, True)
            check_orbit_blocks(p, diag([[1]], u))
    swap_check()
    linear_dimension()
    patching()
    print("[4/5] Solvable groups and the binary variant")
    solvable()
    solvable_four()
    print("[5/5] Mixed words in a cyclic wreath product")
    mixed_cosets()
    print("PASS: all five finite suites")


if __name__ == "__main__":
    main()
