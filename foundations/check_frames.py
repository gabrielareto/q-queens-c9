"""Small exact checks for Frames and overlaps. Python 3.10+, standard library."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations, combinations_with_replacement, product
from math import comb, factorial, prod


def check(got, expected, label):
    if got != expected:
        raise AssertionError(f"{label} gave {got!r}, expected {expected!r}")


def indices(mask):
    """Yield zero-based square indices in an integer bit mask."""
    while mask:
        bit = mask & -mask
        mask ^= bit
        yield bit.bit_length() - 1


def shadows(n):
    cells = list(product(range(n), repeat=2))
    return [
        sum(1 << y for y, (r, c) in enumerate(cells)
            if i == r or j == c or abs(i - r) == abs(j - c))
        for i, j in cells
    ]


def placements(n, limit):
    """Enumerate sets directly in row order, independently of shadow masks."""
    levels = [[] for _ in range(limit + 1)]

    def visit(start, columns, down, up, placed):
        levels[len(placed)].append(placed)
        if len(placed) == limit:
            return
        for i in range(start, n):
            for j in range(n):
                if j in columns or i - j in down or i + j in up:
                    continue
                visit(i + 1, columns | {j}, down | {i - j}, up | {i + j},
                      placed + (i * n + j,))

    visit(0, set(), set(), set(), ())
    return levels


def cliques(S, region, r):
    """Count r pairwise compatible cells inside a bit mask, in increasing order."""
    if r == 0:
        return 1
    if r == 1:
        return region.bit_count()
    count = 0
    while region.bit_count() >= r:
        bit = region & -region
        region ^= bit
        count += cliques(S, region & ~S[bit.bit_length() - 1], r - 1)
    return count


def layer_terms(S, levels):
    """The sixteen sums through order five, indexed by layer sizes."""
    b = [v.bit_count() for v in S]

    def weight(mask):
        return sum(b[x] for x in indices(mask))

    U = [weight(v) for v in S]
    D = [cliques(S, v, 2) for v in S]
    E = [cliques(S, v, 3) for v in S]
    L = Counter({
        '1': len(S), '11': sum(b), '111': sum(v**2 for v in b), '12': sum(D),
        '1111': sum(v * w for v, w in zip(b, U)),
        '112': sum(v * w for v, w in zip(b, D)), '13': sum(E),
        '11111': sum(v**2 for v in U),
        '1112': sum(v * w for v, w in zip(U, D)),
        '113': sum(v * w for v, w in zip(b, E)),
        '14': sum(cliques(S, v, 4) for v in S),
    })
    for x, y in levels[2]:
        T, V = S[x] & S[y], S[x] | S[y]
        L['121'] += T.bit_count() * V.bit_count()
        L['1121'] += weight(T) * V.bit_count()
        L['1211'] += T.bit_count() * weight(V)
        L['122'] += T.bit_count() * cliques(S, V, 2)
    for x, y, z in levels[3]:
        L['131'] += (S[x] & S[y] & S[z]).bit_count() * (S[x] | S[y] | S[z]).bit_count()
    return L


def direct_layers(S, levels):
    """Transfer weights between successive layers without the short formulas."""
    states = {}
    for size, level in enumerate(levels[1:5], start=1):
        states[size] = []
        for P in level:
            union = 0
            for x in P:
                union |= S[x]
            states[size].append((sum(1 << x for x in P), union))
    totals = {}

    def extend(prefix, remaining, weights):
        totals[prefix] = sum(weights.values())
        for size in range(1, remaining + 1):
            next_weights = Counter()
            for cells, region in states[size]:
                next_weights[region] += sum(w for mask, w in weights.items()
                                            if cells & mask == cells)
            extend(prefix + str(size), remaining - size, next_weights)

    extend('1', 4, Counter(S))
    return Counter(totals)


def coverage(S, level):
    """Count (placement, marked cell) pairs by exact coverage, then take moments."""
    profile = [0] * 5
    for P in level:
        for mask in S:
            profile[sum((mask >> x) & 1 for x in P)] += 1
    return [sum(comb(r, j) * count for r, count in enumerate(profile))
            for j in range(5)]


def log_derivative(a):
    """Return s [z^s] log A(z) with a leading zero, using A' = A (log A)'."""
    c = [0]
    for s in range(1, len(a)):
        c.append(s * a[s] - sum(c[i] * a[s - i] for i in range(1, s)))
    return c


def triangle_count(n, ordered_pairs):
    line = (2 * n + 2) * 6 * comb(n, 3) + 24 * comb(n, 4)
    orthogonal = 24 * sum((n - j)**2 for j in range(1, n))
    diagonal = 24 * sum((n - j) * (n - 2*j) for j in range(1, (n - 1)//2 + 1))
    return n*n + 3 * (ordered_pairs - n*n) + line + orthogonal + diagonal


def verify_board(n):
    S = shadows(n)
    levels = placements(n, 6 if n <= 3 else 5)
    a = list(map(len, levels))
    b = [mask.bit_count() for mask in S]
    depths = Counter()
    for x, observed in enumerate(b):
        i, j = divmod(x, n)
        d = min(i, j, n - 1 - i, n - 1 - j)
        depths[d] += 1
        check(observed, 3*n - 2 + 2*d, (n, x, 'shadow'))
    for d in range(n//2 + 1):
        side = n - 2*d
        check(depths[d], 4*(side-1) if side >= 2 else side, (n, d, 'frame'))

    check(3 * sum(b), 10*n**3 - 9*n**2 + 2*n, (n, 'incompatible pairs'))
    check(a[2], comb(n, 3) * (3*n - 1), (n, 'pairs'))
    triangle = sum((S[x] & S[y]).bit_count() for x in range(n*n) for y in indices(S[x]))
    check(triangle, triangle_count(n, sum(b)), (n, 'attack triangles'))
    check(6*a[3], n**6 - 3*n*n*sum(b) + 3*sum(v*v for v in b) - triangle, (n, 'triples'))

    closed = (4*n**6 - 40*n**5 + 158*n**4 - 300*n**3 + 264*n**2
              - 86*n + 3 + (-1)**n * (6*n - 3))
    check(24*a[3], closed, (n, 'triple polynomial'))

    L = layer_terms(S, levels)
    if n <= 5:
        check(L, direct_layers(S, levels), (n, 'layer counts'))
    P = [0] + [sum(v for key, v in L.items() if sum(map(int, key)) == s)
               for s in range(1, 6)]
    check(P, [(-1)**(s+1) * v for s, v in enumerate(log_derivative(a[:6]))], (n, 'P'))
    for m in range(5):
        B = coverage(S, levels[m])
        expected = [n*n*a[m]]
        for j in range(1, 5):
            expected.append(sum((-1)**(s-1-j) * count * a[m+1-s]
                                for key, count in L.items()
                                if len(key) > 1 and int(key[1]) == j
                                and (s := sum(map(int, key))) <= m+1))
        check(B, expected, (n, m, 'overlaps'))
        check(sum((-1)**j * v for j, v in enumerate(B)), (m+1)*a[m+1], (n, m, 'extensions'))
        if n == 8 and m >= 2:
            print(f"n=8, m={m}, B={B}, a_{m+1}={a[m+1]}")
    if n == 8:
        check(a[:6], [1, 64, 1288, 10320, 34568, 46736], '8 by 8')
        check(P[1:], [64, 1520, 45808, 1496160, 50461264], 'P on 8 by 8')
        print(f"n=8, P_1 through P_5 = {P[1:]}")
        order_five = sorted((k, v) for k, v in L.items() if sum(map(int, k)) == 5)
        print(f"n=8, order-five layers = {order_five}")
    if n <= 3:
        verify_omega(S, a)


@cache
def deficits(m, edges):
    """Expand edge factors. A degree above two passes the same filter as two."""
    weights = {(2,) * m: 1}
    for i, j in edges:
        updated = Counter(weights)
        for degrees, sign in weights.items():
            term = list(degrees)
            term[i] = max(0, term[i] - 1)
            term[j] = max(0, term[j] - 1)
            updated[tuple(term)] -= sign
        weights = {d: w for d, w in updated.items() if w}
    return tuple(weights.items())


def filtered_omega(S, limit):
    """Evaluate the degree filter on multisets of cells, allowing repetitions."""
    out = [Fraction(1)] + [Fraction(0)] * limit
    for m in range(1, limit + 1):
        pairs = list(combinations(range(m), 2))
        for X in combinations_with_replacement(range(len(S)), m):
            edges = tuple((i, j) for i, j in pairs if S[X[i]] & (1 << X[j]))
            # Summing the m! orderings cancels the outer m!, up to repeated cells.
            divisor = prod(factorial(v) for v in Counter(X).values())
            for need, sign in deficits(m, edges):
                if sum(need) > limit - m:
                    continue
                poly = [1] + [0] * (limit - m)
                for x, lo in zip(X, need):
                    b = S[x].bit_count()
                    # Coefficients are multiplied by j! throughout this convolution.
                    poly = [sum(comb(j, h) * (-b)**h * poly[j-h] for h in range(lo, j+1))
                            for j in range(limit - m + 1)]
                for j, value in enumerate(poly):
                    out[m+j] += Fraction(sign * value, divisor * factorial(j))
    return out


def verify_omega(S, a):
    omega = filtered_omega(S, 6)
    linear, quadratic = -len(S), sum(v.bit_count() for v in S)
    factor = [Fraction(1), Fraction(linear)]
    for j in range(2, 7):
        factor.append((linear * factor[-1] + quadratic * factor[-2]) / j)
    expected = [sum(factor[j-i] * a[i] for i in range(j+1)) for j in range(7)]
    check(omega, expected, (len(S), 'Omega'))
    check(log_derivative(omega)[3:], log_derivative(a)[3:], (len(S), 'log Omega'))
    check(6*omega[6] - 3*omega[3]**2, log_derivative(a)[6], (len(S), 'degree six'))


def verify_examples():
    for n, first, changed, top, free in [
        (4, [(1, 1), (2, 4)], (3, 4), [6, 5], [2, 1]),
        (5, [(1, 1), (5, 2), (2, 3)], (5, 4), [3, 2], [1, 2]),
        (7, [(1, 1), (7, 2), (6, 4), (2, 5)], (7, 6), [1, 0], [2, 1]),
    ]:
        S = shadows(n)
        second = first.copy()
        second[1] = changed
        lower = []
        for i, cells in enumerate((first, second)):
            X = [(r-1)*n + c-1 for r, c in cells]
            check(all(not S[x] & (1 << y) for x, y in combinations(X, 2)), True, (n, i))
            intersections = []
            for size in range(1, len(X)+1):
                for group in combinations(X, size):
                    mask = (1 << (n*n)) - 1
                    for x in group:
                        mask &= S[x]
                    intersections.append(mask.bit_count())
            check(intersections[-1], top[i], (n, i, 'top overlap'))
            lower.append(intersections[:-1])
            holes = sum(all(not mask & (1 << x) for x in X) for mask in S)
            check(holes, free[i], (n, i, 'holes'))
        check(lower[0], lower[1], (n, 'lower overlaps'))


def verify_support():
    # Coordinates are independent. Check the one-dimensional factor and its weights.
    for n in range(1, 7):
        for k in range(1, 6):
            pairs = list(combinations(range(k), 2))
            support = Counter(tuple(x[i] - x[j] for i, j in pairs)
                              for x in product(range(n), repeat=k))
            check(len(support), n**k - (n-1)**k, (n, k, 'support'))
            for key, v in support.items():
                check(v, n - max(map(abs, key), default=0), (n, k, 'translations'))


if __name__ == '__main__':
    verify_examples()
    verify_support()
    for side in range(1, 9):
        verify_board(side)
    print("All checks passed. Boards 1 to 8, direct layers 1 to 5, filtered Omega 1 to 3.")
