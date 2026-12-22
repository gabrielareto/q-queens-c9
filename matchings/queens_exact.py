"""Nonrecursive exact counts of placements of k queens on a board of side n.

Python >=3.10, standard library only.  No floating point arithmetic.
For a square with holes use queens(n, allowed={(i,j), ...}) with 0-based indices.
Run 'python3 queens_exact.py 8' for one full row, or see test_exact.py.
"""
from math import comb, factorial
from fractions import Fraction


def multiplicity(total, chosen, target):
    """Coefficient for selecting exactly target occupied objects by inversion."""
    if chosen > target or target > total:
        return 0
    return (-1)**(target-chosen) * comb(total-chosen, target-chosen)


def bishop_numbers(edges):
    """All matching numbers of the diagonal graph within one color."""
    # Deleting isolated vertices leaves all matching numbers unchanged.
    if not edges:
        return [1]
    left = {d for d, s in edges}
    right = {s for d, s in edges}
    if len(left) < len(right):
        edges = [(s, d) for d, s in edges]
        left, right = right, left
    ix = {v: i for i, v in enumerate(sorted(right))}
    adj = {u: 0 for u in left}
    for u, v in edges:
        adj[u] |= 1 << ix[v]
    masks = tuple(adj.values())
    m = len(right)
    # Base 2^width exceeds every coefficient of prod_u (1 + z*d_u).
    width = (m+1).bit_length() * len(left)
    digit = (1 << width)-1
    answer = [0]*(m+1)
    weights = [[multiplicity(m, b, j) for j in range(m+1)] for b in range(m+1)]
    for Y in range(1 << m):
        b = Y.bit_count()
        value = 1
        for mask in masks:
            degree = (mask & Y).bit_count()
            if degree:
                value *= 1 + (degree << width)
        value >>= b*width
        for j in range(b, m+1):
            if not value:
                break
            answer[j] += weights[b][j] * (value & digit)
            value >>= width
    return answer


def reverse_bits(x, n):
    return int(format(x, f'0{n}b')[::-1], 2)


def axis_pairs(n, symmetry):
    """Stream ordered retained row/column masks. Only the full board has D4 symmetry."""
    for R in range(1, 1 << n):
        if symmetry and R > reverse_bits(R, n):
            continue
        for C in range(R if symmetry else 1, 1 << n):
            if not symmetry:
                yield R, C, 1
                continue
            rc = reverse_bits(C, n)
            if C <= rc:
                yield R, C, 1 << ((R != reverse_bits(R,n)) + (C != rc) + (R != C))


def queens(n, allowed=None, symmetry=True):
    """Return (Q(0,n),...,Q(n,n)). Holes forbid occupancy and do not block attack."""
    if not isinstance(n, int) or n < 0:
        raise ValueError('n must be a nonnegative integer')
    if allowed is not None:
        allowed = set(allowed)
        if any(not (0 <= i < n and 0 <= j < n) for i, j in allowed):
            raise ValueError('cell outside board')
        symmetry = False
    Q = [1]+[0]*n
    weights = [[multiplicity(n, m, k) for k in range(n+1)] for m in range(n+1)]
    for R, C, mult in axis_pairs(n, symmetry):
        colors = ([], [])
        for i in range(n):
            if R >> i & 1:
                for j in range(n):
                    if (C >> j & 1) and (allowed is None or (i, j) in allowed):
                        colors[(i+j) & 1].append((i-j, i+j))
        a, b = map(bishop_numbers, colors)
        r, c = R.bit_count(), C.bit_count()
        for k in range(max(r, c), min(n, len(a)+len(b)-2)+1):
            bishops = sum(a[i]*b[k-i] for i in range(max(0,k+1-len(b)), min(k+1,len(a))))
            Q[k] += mult * weights[r][k] * weights[c][k] * bishops
    return tuple(Q)


def iid_success(n, k):
    """Direct occupancy identity using the 6n-2 lines. Only advisable for tiny n."""
    if n < 1 or not 0 <= k <= n:
        raise ValueError('require n >= 1 and 0 <= k <= n')
    m = 6*n-2
    masks = [sum(1 << b for b in (i, n+j, 2*n+i-j+n-1, 4*n-1+i+j))
             for i in range(n) for j in range(n)]
    total = 0
    for A in range(1 << m):
        w = multiplicity(m, A.bit_count(), 4*k)
        if w:
            count = sum(A & s == s for s in masks)
            total += w * count**k
    return Fraction(total, n**(2*k))


if __name__ == '__main__':
    import sys
    for arg in sys.argv[1:] or ['8']:
        n = int(arg)
        row = queens(n)
        print(n, row, 'Q(n,n) =', row[n])
