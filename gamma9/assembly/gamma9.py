"""Exact theta_(9,m) and gamma_9(q;n) from seven generating functions.

Run python3 gamma9.py [c91 [q n]] or python3 gamma9.py --compact [c91].
The supplied c91 contributes c91/9! to m=9 alone. See README.md.
"""
from functools import cache
from fractions import Fraction as Q
from hashlib import sha1
from math import factorial as fac, lcm
from pathlib import Path
import sys

DATA = Path(__file__).with_name("data")
# External connected coefficients, not determined by the seven GFs.
C90 = Q(315730076277, 10)
C91 = Q(-5697543507717955661, 8505000)
C100 = Q(-21218347318726, 11)
ORDER = 9


# Polynomials are lists, constant term first. The zero polynomial is [].
def trim(p):
    while p and not p[-1]:
        p.pop()
    return p


def mul(a, b):
    c = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    c[i + j] += x * y
    return trim(c)


def power(a, k):
    p = [1]
    for _ in range(k):
        p = mul(p, a)
    return p


def divrem(a, b):
    r = list(a)
    out = [0] * (len(a) - len(b) + 1)
    while len(r) >= len(b):
        i = len(r) - len(b)
        x = r[-1] * b[-1] if abs(b[-1]) == 1 else Q(r[-1], b[-1])
        out[i] = x
        for j, y in enumerate(b):
            if y:
                r[i + j] -= x * y
        trim(r)
    return out, r


def quotient(a, b):
    c, r = divrem(a, b)
    if r:
        raise ArithmeticError("Inexact polynomial quotient")
    return c


def inverse(a, modulus):
    # Extended Euclidean algorithm for the inverse of a modulo modulus.
    b, a = modulus, divrem(a, modulus)[1]
    u, v = [], [1]
    while a:
        q, r = divrem(b, a)
        w = mul(q, v)
        u.extend([0] * (len(w) - len(u)))
        for j, x in enumerate(w):
            u[j] -= x
        u, v = v, trim(u)
        b, a = a, r
    if len(b) != 1:
        raise ArithmeticError("Noninvertible denominator")
    return [Q(x, b[0]) for x in u]


@cache
def phi(d):
    # Constant term +1, including Phi_1 = 1-z.
    p = [1] + [0] * (d - 1) + [-1]
    for j in range(1, d):
        if d % j == 0:
            p = quotient(p, phi(j))
    return p


def poles(p, d):
    exponents = {}
    for j in range(1, 22):
        while True:
            q, r = divrem(d, phi(j))
            if r:
                break
            if not divrem(p, phi(j))[1]:
                raise ValueError(f"Unreduced fraction at primitive order {j}")
            d = q
            exponents[j] = exponents.get(j, 0) + 1
    if d != [1]:
        raise ValueError("Unaccounted denominator factor")
    return exponents


def read(q):
    raw = (DATA / f"gf_q{q}.txt").read_bytes()
    ids = dict(line.split() for line in (DATA / "origen.tsv").read_text().splitlines()[1:])
    if sha1(f"blob {len(raw)}\0".encode() + raw).hexdigest() != ids[str(q)]:
        raise ValueError(f"Git blob ID mismatch for q={q}")
    p, d = (list(map(int, row.split())) for row in raw.splitlines())
    if not (len(p) < len(d) and d[0] == 1):
        raise ValueError("Expected a proper GF with unit constant denominator")
    return p, d


def top(q, p, d, retained):
    """Expand the partial fractions at the retained cyclotomic factors."""
    L = lcm(*retained)
    out = [[Q(0)] * (ORDER + 1) for _ in range(L)]
    for j, e in retained.items():
        h = power(phi(j), e)
        other = quotient(d, h)
        a = divrem(mul(divrem(p, h)[1], inverse(other, h)), h)[1]
        # a/Phi_j^e = b/(1-z^j)^e, with deg b < j*e.
        b = mul(a, power(quotient([1] + [0] * (j - 1) + [-1], phi(j)), e))
        for t, value in enumerate(b):
            if value:
                # [z^n] z^t/(1-z^j)^e = binom((n-t)/j+e-1,e-1) when j | n-t.
                poly = [Q(value, j ** (e - 1) * fac(e - 1))]
                for k in range(1, e):
                    poly = mul(poly, [j * k - t, 1])
                for r in range(t % j, L, j):
                    for i in range(max(0, 2 * q - ORDER), e):
                        out[r][2 * q - i] += poly[i]
    return out


def inputs():
    rows = {0: [[Q(1)] + [Q(0)] * ORDER], 1: [[Q(1)] + [Q(0)] * ORDER]}
    for q in range(2, 9):
        p, d = read(q)
        retained = {j: e for j, e in poles(p, d).items() if e > 2 * q - ORDER}
        rows[q] = top(q, p, d, retained)
    return rows


def expand(rows, r, c91):
    """x marks degree drop and y marks queens. Return B_s and U_m."""
    # A_s = sum_i gamma_i(s;r) x^i. B_s = s [y^s] log(sum_s A_s y^s).
    a = [rows[q][r % len(rows[q])] for q in range(9)]
    b = {}
    for s in range(1, 9):
        v = [s * x for x in a[s]]
        for j in range(1, s):
            for i, x in enumerate(mul(b[j], a[s - j])[:ORDER + 1]):
                v[i] -= x
        if any(v[:s - 1]):
            raise ArithmeticError(f"Connected degree bound violated at s={s}")
        b[s] = v
    b[9] = [0] * 8 + [C90 / fac(8), Q(c91) / fac(8)]
    b[10] = [0] * 9 + [C100 / fac(9)]
    # U = A exp(-y). Removing singletons means starting at s=2.
    u = [[Q(1)] + [Q(0)] * ORDER]
    for m in range(1, 2 * ORDER + 1):
        v = [Q(0)] * (ORDER + 1)
        for s in range(2, min(m, 10) + 1):
            for i, x in enumerate(mul(b[s], u[m - s])[:ORDER + 1]):
                v[i] += x
        u.append([x / m for x in v])
    return b, u


def solve(c91=C91, rows=None):
    """table[r][m] = theta_(9,m)(r) for a complete period."""
    if rows is None:
        rows = inputs()
    period = lcm(*(len(v) for v in rows.values()))
    return [[u[ORDER] for u in expand(rows, r, c91)[1]] for r in range(period)]


def gamma9(table, q, n):
    if q < 0:
        raise ValueError("q must be nonnegative")
    return sum((x / fac(q - m) for m, x in enumerate(table[n % len(table)]) if m <= q), Q(0))


def components(values):
    """Project onto seven simple periodic functions and check exact recovery."""
    def mean(d, r):
        return sum(values[r::d]) / (len(values) // d)
    a = (mean(3, 1) + mean(3, 2)) / 2
    b = (mean(2, 0) - mean(2, 1)) / 2
    c = mean(3, 0) - a
    d = (mean(3, 1) - mean(3, 2)) / 2
    e = (mean(4, 0) - mean(4, 2)) / 2
    f = (mean(4, 1) - mean(4, 3)) / 2
    g = (mean(5, 0) - mean(1, 0)) / 2
    for r, value in enumerate(values):
        test = (a + b * (-1)**r + c * (r % 3 == 0) + d * (0, 1, -1)[r % 3]
                + (e, f, -e, -f)[r % 4] + g * (2, 0, -1, -1, 0)[r % 5])
        if test != value:
            raise ArithmeticError(f"Unrepresented term on residue {r}")
    return a, b, c, d, e, f, g


def report(table, compact=False):
    if compact:
        yield ("m", *"ABCDEFG")
        for m in range(5, 19):
            yield (m, *components([row[m] for row in table]))
    else:
        yield ("r", *(f"m{m}" for m in range(5, 19)))
        for r, row in enumerate(table):
            yield (r, *row[5:])


if __name__ == "__main__":
    args = sys.argv[1:]
    compact = args[:1] == ["--compact"]
    if compact:
        args.pop(0)
    if len(args) > 1 and (compact or len(args) != 3):
        raise SystemExit("Usage: python3 gamma9.py [c91 [q n]] or gamma9.py --compact [c91]")
    theta = solve(Q(args[0]) if args else C91)
    if len(args) == 3:
        print(gamma9(theta, int(args[1]), int(args[2])))
    else:
        for row in report(theta, compact):
            print(*row, sep="\t")
