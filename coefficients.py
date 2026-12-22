"""Read exact q-queens coefficients at degree loss <= 9 from records/coefficients.json.

Python 3.10+ standard library. The functions return fractions.Fraction instances.
Try gamma(9, 9, 9) or connected(9, 1, 9). The last argument is the board side.
"""
from argparse import ArgumentParser
from fractions import Fraction
from functools import cache
import json
from math import factorial
from pathlib import Path


@cache
def _tables():
    obj = json.loads((Path(__file__).resolve().parent/'records/coefficients.json').read_text(encoding='utf-8'))
    if obj['schema_version'] != 1:
        raise ValueError('Unknown coefficient record format')
    def index(rows, labels):
        return {tuple(row[x] for x in labels): tuple(map(Fraction, row['values'])) for row in rows}
    return (index(obj['connected'], ('k','j')), index(obj['theta'], ('i','m')))


def _require_int(*args):
    if any(type(x) is not int for x in args):
        raise TypeError('Indices and board size must be integers.')


def connected(k, j, n):
    """Coefficient of n^(k+1-j) in the labelled connected term C_k."""
    _require_int(k, j, n)
    if n < 1:
        raise ValueError('Board side must be positive.')
    row = _tables()[0].get((k, j))
    if row is None:
        raise ValueError('Require k>=1, 0<=j<=k+1 and k-1+j<=9.')
    return row[n % len(row)]


def gamma(i, q, n):
    """Coefficient of n^(2q-i) in the unlabelled count on the residue of n."""
    _require_int(i, q, n)
    if not (0 <= i <= 9 and q >= 0 and n >= 1):
        raise ValueError('Require 0<=i<=9, q>=0 and n>=1.')
    theta = _tables()[1]
    result = Fraction()
    for m in range(min(q, 2*i) + 1):
        values = theta.get((i, m))
        if values is not None:
            result += values[n % len(values)] / factorial(q-m)
    return result


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    group = parser.add_subparsers(dest='operation', required=True)
    for name, args in [('gamma', ('i','q','n')), ('connected', ('k','j','n'))]:
        sub = group.add_parser(name)
        for arg in args:
            sub.add_argument(arg, type=int)
    cfg = parser.parse_args()
    try:
        if cfg.operation == 'gamma':
            print(gamma(cfg.i, cfg.q, cfg.n))
        else:
            print(connected(cfg.k, cfg.j, cfg.n))
    except ValueError as exc:
        parser.error(str(exc))
