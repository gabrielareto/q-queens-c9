"""Reproduce the two connected coefficients and gamma_9. No downloads.
Run with Python 3.10+ without -O. The --full option also performs
the twelve-state calculation and the small-board partition audit.
"""
from pathlib import Path
from fractions import Fraction as Q
from math import factorial
import sys
import argparse

BASE=Path(__file__).resolve().parent
for d in ('kernels','direct','audit','assembly'):
    sys.path.insert(0,str(BASE/d))
from solve import solve as trace_solve
from volumes import continuous
from gamma9 import C90,C91,C100,inputs,expand,gamma9,solve as theta
from verify import verify
from finite import test as check_finite
from polygons import build,mass
from walks import all_traces


def run(workers=1,full=False):
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    print('Tree integrals (continuous profiles)',flush=True)
    top=continuous(10,False)
    assert top[9]==C90 and top[10]==C100
    print('c(9,0) =',top[9], ' c(10,0) =',top[10])
    print('Cycle sums (transformed kernels)',flush=True)
    second=trace_solve(9,workers)
    assert second[-1]==C91
    rows=inputs()
    for r in range(60):
        b,_=expand(rows,r,second[-1])
        for i in range(2,9):
            assert b[i][i-1]*factorial(i-1)==top[i]
            assert b[i][i]*factorial(i-1)==second[i-2]
    print('All available GF leading and second coefficients agree.',flush=True)
    verify()
    table=theta(second[-1],rows)
    assert gamma9(table,9,9)==Q(-1315792518880655559691,237644668800000)
    if full:
        print('Direct calculation (four directions, twelve states)',flush=True)
        B,A,D=build(10)
        for k in range(1,11):
            assert mass(A[k])==mass(D[k])==top[k]*Q((-1)**(k-1),factorial(k-1))
        z=all_traces(9,B,verbose=False)
        lines=['k\tc(k,1)\t'+'\t'.join('m'+str(m) for m in range(2,10))]
        for k in range(2,10):
            w=[z[k,m] for m in range(2,k+1)]
            assert sum(w)==second[k-2]
            lines.append('\t'.join(map(str,[k,sum(w),*w]))+'\t'*(9-k))
        assert '\n'.join(lines)+'\n'==(BASE/'cycles.tsv').read_text()
        print('All direct cycle lengths checked. c(9,1) =',sum(w),flush=True)
        print('Small-board audit (partitions, ranks, weights and finite traces)',flush=True)
        for k in range(2,6):check_finite(k)
    print('All requested checks passed.',flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=1,help='worker processes in the transformed calculation (1 to 5)')
    parser.add_argument('--full',action='store_true',help='include the slower direct calculation and all finite audits')
    a=parser.parse_args()
    if not 1<=a.workers<=5:parser.error('choose from 1 to 5 workers')
    run(a.workers,a.full)
