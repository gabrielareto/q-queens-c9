"""Small smoke tests at the two fixed band counts in the time bound.
Keep n small. Dimensions in this implementation grow quickly.
"""
from queens_bands import band_queens
from reference import REFERENCE
from time import perf_counter

for b,n,full in [(128,4,True),(128,5,True),(2048,3,False),(2048,4,False)]:
    start=perf_counter()
    ans=band_queens(n,b,full_only=full)
    ref=REFERENCE[n][-1] if full else REFERENCE[n]
    if ans!=ref:
        raise ArithmeticError((ans,ref))
    print("B",b,"n",n,"result",ans,"passed",perf_counter()-start,flush=True)
