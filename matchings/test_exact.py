"""Test the two finite formulas, using only the standard library. Run without -O."""
from reference import direct, DIAGONAL, REFERENCE
from math import factorial
from random import Random
from fractions import Fraction
from queens_exact import queens, iid_success
from time import perf_counter
import sys
if not __debug__:
    raise RuntimeError("Run without -O")

limit = int(sys.argv[1]) if len(sys.argv)>1 else 8
assert 1 <= limit <= 10
for n in range(1,4):
    for k in range(n+1):
        assert iid_success(n,k) == Fraction(factorial(k)*REFERENCE[n][k],n**(2*k))
print('Direct all-line occupancy formula: n=1..3, every k passed.',flush=True)
rng = Random(20261221)
cases=0
for n in range(1,6):
    cells=[(i,j) for i in range(n) for j in range(n)]
    assert direct(n,cells)==REFERENCE[n]
    if n<=3:
        samples=([c for i,c in enumerate(cells) if a>>i & 1] for a in range(1<<(n*n)))
    else:
        samples=([c for c in cells if rng.randrange(3)] for _ in range(30))
    for allowed in samples:
        assert queens(n, allowed)==direct(n, allowed), (n,allowed)
        cases+=1
print('Boards with arbitrary masks compared to exhaustive listing:',cases,flush=True)
for n in range(limit+1):
    start=perf_counter()
    Q=queens(n)
    assert Q == REFERENCE[n] and Q[-1] == DIAGONAL[n],(n,Q)
    if n<=6:
        assert queens(n,symmetry=False)==Q
    print(n, Q, '%.3f s'%(perf_counter()-start),flush=True)
print('All checks passed.',flush=True)
