"""Independent finite checks for Sharp lengths of direct sums of matrix algebras
and separating invariants. Requires Python 3.10+ and only the standard library.
The assertions supplement the arguments in the paper.
"""
from collections import Counter
from itertools import permutations, product
from math import comb, isqrt


def lengths(n, points, p, kind):
    """BFS in the regular module. The row operators below are right products.
    In the jet case block i holds the coefficient of x^i modulo x^k.
    Otherwise block i holds the evaluation at points[i].
    """
    k = len(points)
    size = k * n * n
    generators = [dict() for _ in range(2 + (len(points[0]) if kind == "grid" else 0))]

    def coord(b, i, j):
        return (b * n + i) * n + j

    one = {}
    for b, point in enumerate(points):
        for i in range(n):
            if kind != "jet" or b == 0:
                one[coord(b, i, i)] = 1
            for j in range(1, n):
                generators[0][coord(b, i, j)] = (coord(b, i, j - 1), 1)
            first, last = coord(b, i, 0), coord(b, i, n - 1)
            generators[1][first] = (last, 1)
            if kind == "split":
                generators[0][first] = (last, point[0])
            if kind == "jet" and b + 1 < k:
                generators[0][first] = (coord(b + 1, i, n - 1), 1)
            if kind == "grid":
                for j, a in enumerate(point):
                    generators[j + 2][first] = (last, a)

    pivots = {}

    def insert(row):
        while row:
            i = min(row)
            c = row[i]
            if i not in pivots:
                inv = pow(c, -1, p)
                pivots[i] = {j: x * inv % p for j, x in row.items()}
                return pivots[i]
            for j, x in pivots[i].items():
                y = (row.get(j, 0) - c * x) % p
                if y:
                    row[j] = y
                else:
                    row.pop(j, None)
        return None

    fresh = [insert(one)]
    dimensions = [1]
    while len(pivots) < size:
        new = []
        for vec in fresh:
            for op in generators:
                row = {}
                for a, x in vec.items():
                    if a in op:
                        j, c = op[a]
                        row[j] = (row.get(j, 0) + c * x) % p
                pivot = insert({j: x for j, x in row.items() if x})
                if pivot is not None:
                    new.append(pivot)
        assert new, (kind, n, k, dimensions)
        fresh = new
        dimensions.append(len(pivots))
    return dimensions


def examples():
    for kind in ("split", "jet"):
        count = 0
        gaps = Counter()
        for prime in (2, 3, 5, 7):
            for k in range(2, (prime if kind == "split" else 6) + 1):
                for n in range(1, 8):
                    ds = lengths(n, [(i,) for i in range(k)], prime, kind)
                    assert len(ds) - 1 == (k + 1) * n - 2
                    gaps[ds[-1] - ds[-2]] += 1
                    count += 1
        print(kind, "cases", count, "last rank increments", sorted(gaps.items()))

    for prime, r in ((2, 1), (2, 2), (2, 3), (2, 4), (3, 2), (5, 2)):
        grid = list(product(range(prime), repeat=r))
        observed = []
        for n in range(1, 5):
            ds = lengths(n, grid, prime, "grid")
            assert len(ds) - 1 == n * ((prime - 1) * r + 1) - 1
            observed.append(len(ds) - 1)
        print("grid", prime, r, "lengths for orders 1..4", observed)


def two_binary_summands():
    # A 2 by 2 matrix is a four-bit integer, in row-major order.
    def mult(a, b):
        return sum((((a >> (2 * i)) & 1) * ((b >> j) & 1) ^
                    ((a >> (2 * i + 1)) & 1) * ((b >> (2 + j)) & 1))
                   << (2 * i + j) for i in range(2) for j in range(2))

    table = [[mult(a, b) for b in range(16)] for a in range(16)]

    def mul(x, y):
        return table[x & 15][y & 15] | (table[x >> 4][y >> 4] << 4)

    dist = Counter()
    for x, y in product(range(256), repeat=2):
        rows = {8: 153}
        level = [153]  # (I, I)
        step = 0
        while level and len(rows) < 8:
            nxt = []
            for u in level:
                for a in (x, y):
                    z = mul(u, a)
                    while z and z.bit_length() in rows:
                        z ^= rows[z.bit_length()]
                    if z:
                        rows[z.bit_length()] = z
                        nxt.append(z)
            level = nxt
            step += 1
        if len(rows) == 8:
            dist[step] += 1
    assert max(dist) == 4
    print("F2, two 2 by 2 summands, all 65536 ordered pairs, generating by length",
          sorted(dist.items()))


def partitions(n, limit):
    if n == 0:
        yield ()
    else:
        for first in range(min(n, limit), 0, -1):
            for rest in partitions(n - first, first):
                yield (first,) + rest


def arithmetic():
    # Nine times the lower bound for twice the dimension, without rounding.
    cases = 0
    for h in range(1, 61):
        for z in range(61):
            for x in range(-1, 61):
                u = h + z
                M = 3 * u + x
                l = M - u - h + 1
                J = l + 1 - h
                L = (9 * ((l + 1) * (l + 2) + 2 + 2 * (M + 1 - u - l) * u +
                          u * (u - 1) + (h - u) * (h - 1)) +
                     6 * (h - 2) * J - 4 * (M + 2) ** 2)
                assert L == 32 + 17*x + 5*x*x + 12*x*z + 18*z + 9*z*z + 3*h*z > 0
                cases += 1
    print("dimension polynomial checks", cases)
    # Smallest integer L with L >= t and 2D <= (L + 2/3)^2.
    cases = 0
    parts = 0
    for t in range(1, 35):
        for a in partitions(t, t):
            D = sum(y*y for y in a)
            L = max(t, (isqrt(18*D - 1) + 1) // 3)
            assert (3*L + 2)**2 >= 18*D
            assert L == t or (3*L - 1)**2 < 18*D
            parts += 1
            for h in range(1, a[0]):
                R = sum(y for y in a if y > h)
                assert R * (L - h) + h * (h+1) + 1 > D
                cases += 1
    print("block partitions", parts, "last comparison checks", cases)


def alternating_trace():
    # The chosen intervening matrix units turn the Capelli polynomial into
    # the determinant of four row-major lists times a fixed matrix unit.
    signs = [(sig, (-1) ** sum(sig[i] > sig[j] for i in range(4) for j in range(i+1, 4)))
             for sig in permutations(range(4))]

    def det(xs):
        return sum(sign * xs[0][a] * xs[1][b] * xs[2][c] * xs[3][d]
                   for (a, b, c, d), sign in signs)

    def multiply(x, y):
        a, b, c, d = x
        e, f, g, h = y
        return a*e + b*g, a*f + b*h, c*e + d*g, c*f + d*h

    standard = [tuple(int(i == j) for j in range(4)) for i in range(4)]
    transformed = [(1, 1, 0, 0), (0, 1, 1, 0), (0, 0, 1, 1), (0, 0, 0, 1)]
    singular = [standard[0], standard[1], (1, 1, 0, 0), standard[3]]
    cases = 0
    for p in (2, 3, 5):
        eta = 2 if p == 2 else 1
        for z in product(range(p), repeat=4):
            def action(x):
                zx = multiply(z, x)
                if eta == 2:
                    return multiply(zx, z)
                return tuple(a * pow(2, -1, p) for a in zx)

            for xs in (standard, transformed, singular):
                lhs = sum(det(xs[:j] + [action(x)] + xs[j+1:]) for j, x in enumerate(xs))
                rhs = (z[0] + z[3]) ** eta * det(xs)
                assert (lhs - rhs) % p == 0
                cases += 1
    print("alternating trace checks", cases)


def mixed_examples():
    def product2(x, y):
        a, b, c, d = x
        e, f, g, h = y
        return (a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h)

    def flatten(blocks):
        return [x for block in blocks for x in block]

    def multiply(x, y):
        return flatten(product2(x[i:i+4], y[i:i+4]) for i in range(0, 4*k, 4)) + [
            a * c for a, c in zip(x[4*k:], y[4*k:])]

    cases = Counter()
    for p in (3, 5, 7, 11):
        for b in range(1, 5):
            chars = [(0, 0), (1, 0), (0, 1), (1, 1)][:b]
            for k in range(2, p - (b+1)//2 + 1):
                P = [1, 0, 0, 0]*k + [x for x, _ in chars]
                Q = flatten((a, 1, -a*a, -a) if b <= 2 else
                            (a, 1, a*(1-a), 1-a) for a in range(1 + (b > 2), k + 1 + (b > 2)))
                Q.extend(y for _, y in chars)
                pivots = {}

                def insert(row):
                    for i, x in enumerate(row):
                        if x % p:
                            if i not in pivots:
                                pivots[i] = [(v * pow(x, -1, p)) % p for v in row]
                                return
                            row[:] = [(a - x*c) % p for a, c in zip(row, pivots[i])]

                one = [1, 0, 0, 1]*k + [1]*b
                insert(one)
                left, right = one, one
                target = 2*k + b//2
                for j in range(1, target+1):
                    left, right = multiply(right, P), multiply(left, Q)
                    insert(left.copy())
                    insert(right.copy())
                    assert len(pivots) == min(1+2*j, 4*k+b)
                cases[b] += 1
    print("mixed examples by number of scalar summands", sorted(cases.items()))


def dihedral():
    # The basis index (a,i) denotes z^a b^i.  The group elements reached are
    # linearly independent in every characteristic.
    cases = 0
    for n in range(3, 19):
        basis = list(product(range(n), range(2)))

        def mul(x, y):
            a, i = x
            b, j = y
            return (a + (-1)**i * b) % n, i ^ j

        seen = {(0, 0)}
        letters = [(0, 1), (1, 1)]
        for j in range(1, n+1):
            seen |= {mul(x, y) for x in seen for y in letters}
            assert len(seen) == min(2*j + 1, 2*n)
        for p in (2, 3, 5, 7):
            pivots = {}
            for u in basis:
                row = [int(x == mul((1, 0), u)) - int(x == mul((n-1, 0), u))
                       for x in basis]
                for j, a in enumerate(row):
                    if a % p:
                        if j not in pivots:
                            pivots[j] = [(v * pow(a, -1, p)) % p for v in row]
                            break
                        row[:] = [(v - a*w) % p for v, w in zip(row, pivots[j])]
            assert len(pivots) == 2 * (n - (2 if n % 2 == 0 else 1))
            cases += 1
    print("dihedral reflection lengths and commutator ideal ranks", cases)


def frobenius():
    cases = 0
    for p in (2, 3, 5, 7):
        for d in (1, p, p*p):
            for extra in range(8):
                for x, y in product(range(p), repeat=2):
                    def coeff(a, k):
                        return sum(comb(extra, k-i) * comb(d, i) * pow(a, i, p)
                                   for i in range(k+1)) % p
                    for k in range(d):
                        assert coeff(x, k) == coeff(y, k)
                    assert (coeff(x, d) - coeff(y, d)) % p == pow(x-y, d, p)
                    cases += 1
    print("Frobenius coefficient checks", cases)


if __name__ == "__main__":
    examples()
    two_binary_summands()
    mixed_examples()
    dihedral()
    arithmetic()
    alternating_trace()
    frobenius()

