"""Cross-check the repository from a clean checkout. Use Python 3.10+ without -O."""
import argparse
import csv
from fractions import Fraction as Q
import json
from math import factorial as fac, comb
from pathlib import Path
import subprocess
import sys
from coefficients import connected, gamma

ROOT = Path(__file__).resolve().parent


def run(*args):
    print('$ python3',*args,flush=True)
    subprocess.run([sys.executable,'-B',*args],check=True,cwd=ROOT)


def lookup_checks():
    from gamma9.consulta import gamma9
    from records.trees import board
    obj = json.loads((ROOT/'records/coefficients.json').read_text(encoding='utf-8'))
    for table in ('connected','theta'):
        for row in obj[table]:
            p = row['period']
            v = row['values']
            assert len(v) == p and 60 % p == 0
            assert all(v != v[i:] + v[:i] for i in range(1,p))
            assert all(str(Q(x)) == x for x in v)
    # Differentiate the exponential formula and compare with the stored
    # coefficient functions for a range covering every nonsingleton size.
    for n in range(1,61):
        g = [[gamma(i,q,n) for i in range(10)] for q in range(20)]
        for q in range(20):
            assert g[q][9] == gamma9(q,n)
            assert g[q][0] == Q(1,fac(q))
            for i in range(10):
                assert q*g[q][i] == sum(
                    connected(k,j,n)*g[q-k][i-(k-1+j)]/fac(k-1)
                    for k in range(1,min(q,i+1)+1)
                    for j in range(min(k+1,i+1-k)+1))
    with (ROOT/'records/placements.tsv').open() as fp:
        for row in csv.DictReader(fp, delimiter='\t'):
            n,q,count = (int(row[t]) for t in ('n','q','a_q'))
            if n>0 and q<=4:
                assert sum(gamma(i,q,n)*n**(2*q-i) for i in range(2*q+1)) == count
    with (ROOT/'gamma9/cycles.tsv').open() as fp:
        for row in csv.DictReader(fp,delimiter='\t'):
            k = int(row['k'])
            assert sum(Q(row['m'+str(j)]) for j in range(2,k+1)) == (
                Q(row['c(k,1)'])) == connected(k,1,1)
    assert board(1,10)[1:] == tuple(comb(4*k,k)//(3*k+1) for k in range(1,11))
    assert gamma(8,9,9) == Q(22856620471903163,34292160000)
    assert gamma(9,9,9) == Q(-1315792518880655559691,237644668800000)
    assert connected(3,3,2) == -20 and connected(3,3,1) == -23
    print('Period, exact encoding, exponential identity, lookup, small counts and cycles agree.',flush=True)


def main():
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--full',action='store_true',help='recompute ingredients and finite audits')
    parser.add_argument('--workers',type=int,choices=range(1,6),default=1)
    args = parser.parse_args()
    run('records/rebuild.py')
    lookup_checks()
    run('gamma9/assembly/verify.py')
    if args.full:
        from records.trees import coefficients
        from volumes import continuous
        a = continuous(10)
        assert a == [None] + [connected(k,0,1) for k in range(1,11)]
        assert coefficients(10,offset=1) == coefficients(10,offset=2) == a
        print('Two lattice grids and continuous tree integrals agree through k=10.',flush=True)
        run('gamma9/reproduce.py','--full','--workers',str(args.workers))
        run('gamma9/audit/pair.py')
        run('foundations/check_frames.py')
        run('matchings/test_exact.py','7')
        run('matchings/test_geometry.py','7')
        run('matchings/test_bands.py')
    print('All requested repository checks passed.',flush=True)


if __name__ == '__main__':
    main()
