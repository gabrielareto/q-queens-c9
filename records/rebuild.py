"""Reconstruct the loss <= 9 coefficient records, with no numerical fitting.

Run from the root using python3 records/rebuild.py. Pass --print to emit
the canonical JSON on stdout instead of comparing against the checked-in file.
"""
from csv import DictReader
from fractions import Fraction as Q
import json
from math import factorial as fac
from pathlib import Path
import sys
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'gamma9' / 'assembly'))
import gamma9 as source


def encode(values):
    """Shortest repeating initial segment, indexed starting at residue zero."""
    assert len(values) == 60
    for p in (1, 2, 3, 4, 5, 6, 10, 12, 15, 20, 30, 60):
        if all(v == values[i % p] for i, v in enumerate(values)):
            return {'period': p, 'values': [str(Q(v)) for v in values[:p]]}
    raise ArithmeticError("Period exceeds 60")


def load_table(path):
    with path.open(encoding='utf-8', newline='') as fp:
        return list(DictReader(fp, delimiter='\t'))


def build():
    data = source.inputs()
    blocks = [source.expand(data, r, source.C91) for r in range(60)]
    connected, theta = [], []
    for k in range(1, 11):
        for j in range(1 + min(k + 1, 10 - k)):
            loss = k - 1 + j
            values = [b[k][loss] * fac(k - 1) for b, u in blocks]
            tag = ('singleton' if k == 1 else 'input-gf' if k <= 8 else
                   'trees' if j == 0 else 'one-cycle')
            connected.append(dict(k=k, j=j, n_power=k + 1 - j, loss=loss,
                                  source=tag, **encode(values)))
    for i in range(10):
        for m in range(19):
            values = [u[m][i] for b, u in blocks]
            if any(values):
                assert m <= 2*i and i <= 2*m
                theta.append(dict(i=i, m=m, **encode(values)))
    # Compare both compact forms, including the original six-residue table.
    for i, path in [(8, ROOT/'theta8.tsv'), (9, ROOT/'gamma9/assembly/theta9_compact.tsv')]:
        table = load_table(path)
        assert [int(r['m']) for r in table] == [r['m'] for r in theta if r['i'] == i]
        for row in table:
            m = int(row['m'])
            wave = source.components([u[m][i] for b, u in blocks])
            assert wave == tuple(Q(row.get(key, '0')) for key in 'ABCDEFG')
    # All direct counts of up to eight pieces in the supplied triangle agree
    # with formal series division of the seven data files.
    exact = {(int(r['n']), int(r['q'])): int(r['a_q']) for r in load_table(ROOT/'records/placements.tsv')}
    assert set(exact) == {(n,q) for n in range(16) for q in range(n+1)}
    for q in range(2, 9):
        num, den = source.read(q)
        for n in range(16):
            assert sum(d * exact.get((n-s,q), 0) for s,d in enumerate(den[:n+1])) == (
                num[n] if n < len(num) else 0)
    return {
        'schema_version': 1,
        'model': 'ordinary n by n board, indistinguishable nonattacking queens, distinct symmetric images counted separately',
        'domain': 'n >= 1, q >= 0, k >= 1, all integers. Degree loss i = 0,...,9.',
        'normalization': 'C_k(n) = k! [t^k] log(sum_q a_q(n) t^q). c(k,j) = [n^(k+1-j)] C_k(n) has loss k-1+j.',
        'encoding': 'Each values array contains exact rational strings. Read values[n % period]. Missing theta entries within the declared range are zero. Missing connected entries are outside the data domain.',
        'evaluation': 'gamma_i(q;n) = sum_{0 <= m <= min(q,2*i)} theta(i,m;n)/(q-m)! multiplies n^(2*q-i) in a_q(n).',
        'evidence': {
            'singleton': 'C_1 = n^2',
            'input-gf': 'Formal logarithm of the generating functions for q=2,...,8, expanded through loss 9. See gamma9/assembly/README.md.',
            'trees': 'k=9 and k=10 leading coefficients. Compare records/trees.py and volumes.py.',
            'one-cycle': 'k=9 second coefficient. Two rational integrations share the reduction in gamma9/Queens_gamma9.tex. No independent proof verification.',
            'scope': 'Research calculation initiated by Gabriel Arellano and developed with ChatGPT. No claim of priority. See records/README.md for dependencies.'
        },
        'connected': connected,
        'theta': theta,
    }


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    obj = build()
    payload = json.dumps(obj, indent=2, ensure_ascii=False) + '\n'
    if sys.argv[1:] == ['--print']:
        sys.stdout.buffer.write(payload.encode('utf-8'))
    elif len(sys.argv) == 1:
        assert payload == (ROOT/'records/coefficients.json').read_text(encoding='utf-8')
        print('Rebuilt',len(obj['connected']),'connected and',len(obj['theta']),'theta records.')
        print('Both compact tables and 112 generating-function checks agree.')
    else:
        raise SystemExit('Usage: python3 records/rebuild.py [--print]')
