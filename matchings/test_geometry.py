"""Reproduce the independent tests of the geometric refinements."""
from queens_signed import signed_queens, sign_weights
from queens_bands import band_queens
from random import Random
from verify_bound import certificate, F
from reference import REFERENCE, DIAGONAL, direct
import sys
if not __debug__:
    raise RuntimeError("Run without -O")

limit=int(sys.argv[1]) if len(sys.argv)>1 else 8
assert 1<=limit<=10
for m in range(25):
    for j in range(m+1):
        sign_weights(m,j)
print("All sign filters through 24 variables certified.",flush=True)
rng=Random(20261221)
cases=0
for n in range(1,6):
    cells=[(i,j) for i in range(n) for j in range(n)]
    if n<=3:
        samples=([c for i,c in enumerate(cells) if a>>i & 1] for a in range(1<<(n*n)))
    else:
        samples=([c for c in cells if rng.randrange(3)] for _ in range(30))
    for allowed in samples:
        expected=direct(n, allowed)
        assert signed_queens(n,allowed,full_only=False)==expected
        assert signed_queens(n,allowed)==expected[-1]
        if n<=3 or cases%10==0:
            assert band_queens(n,b=2,allowed=allowed,full_only=False)==expected
            assert band_queens(n,b=3,allowed=allowed)==expected[-1]
        cases+=1
print(cases,'allowed sets, including 536 tests of both banded variants.',flush=True)
for n in range(7):
    for b in (2,3):
        assert band_queens(n,b=b,full_only=False)==REFERENCE[n]
        assert band_queens(n,b=b)==DIAGONAL[n]
    print('Banded',n,'passed.',flush=True)
for n in range(limit+1):
    row=signed_queens(n,full_only=False)
    assert row==REFERENCE[n] and row[-1]==DIAGONAL[n]
    if n<=8:
        assert signed_queens(n)==row[-1]
    print('Single group',n,row,flush=True)
certificate(2,F(37,5))
certificate(1,F(371,50))
certificate(1,F(37,5),2048)
print("All checks passed.")
