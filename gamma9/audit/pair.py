"""Check the doubled-pair term using only scalar tree profiles.
The z^(k-2) coefficient of int h^2 gives the unsigned contribution
after multiplication by (3/2) k!. No trace or cycle composition is used.
"""
from csv import DictReader
from fractions import Fraction as Q
from math import factorial
from pathlib import Path
import sys
ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'kernels'))
from volumes import H, constant, integral, project, at


def square(profiles, degree):
    # Piecewise polynomial for [z^degree] w(s)^2 in one variable s.
    knots = sorted({t for f in profiles for l, r, _ in f for t in (l, r)})
    out = []
    for l, r in zip(knots, knots[1:]):
        x = (l + r) / 2
        poly = [Q(0)] * (degree + 1)
        for i in range(degree + 1):
            for a, u in enumerate(at(profiles[i], x)):
                for b, v in enumerate(at(profiles[degree-i], x)):
                    poly[a + b] += u*v
        out.append((l, r, tuple(poly)))
    return tuple(out)


def check():
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    with (ROOT / 'cycles.tsv').open() as src:
        expected = {int(r['k']): Q(r['m2']) for r in DictReader(src, delimiter='\t')}
    A, D = [constant(H)], [constant(Q(1))]
    axes, diagonals = [], []
    for k in range(2, 10):
        axes.append(square(A, k-2))
        diagonals.append(square(D, k-2))
        # Product of the squares of all four profiles equals h^2.
        value = integral(project(axes, diagonals, False))
        assert value == integral(project(axes, diagonals, True))
        answer = (-1)**k * factorial(k) * Q(3, 2) * value
        assert answer == expected[k]
        print(k, answer)
        if k < 9:
            a, d = project(A, D, False), project(A, D, True)
            A.append(a)
            D.append(d)


if __name__ == '__main__':
    check()
