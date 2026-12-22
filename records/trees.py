"""Leading connected coefficients for queens. Only Python 3 standard library."""
from math import comb, factorial
from fractions import Fraction
from functools import lru_cache

KNOWN = [None, 1, Fraction(-10,3), Fraction(61,2), Fraction(-2424,5),
         Fraction(33553,3), -340864, Fraction(51842363,4), Fraction(-5325813865,9)]

def convolution(a,b,k):
    return sum(a[i]*b[k-i] for i in range(k+1))

@lru_cache(None)
def board(n,s):
    """T_1(n),...,T_s(n), using 90 degree symmetry for the line sums."""
    axis=[[1] for _ in range(n)]
    diag=[[1] for _ in range(2*n-1)]
    # For each orbit representative cache the coefficients of two products.
    cells=[]
    for x in range((n+1)//2):
        for y in range(x+1):
            cells.append((x,y,n-1-x+y,x+y,[],[]))
    result=[0]
    for k in range(s):
        a=[0]*n
        b=[0]*(2*n-1)
        for x,y,d,e,p,q in cells:
            p.append(convolution(axis[x],axis[y],k))
            q.append(convolution(diag[d],diag[e],k))
            value=convolution(p,q,k)
            for i,j in {(i,j) for u,v in ((x,y),(y,x)) for i in (u,n-1-u) for j in (v,n-1-v)}:
                a[i]+=value
                b[i+j]+=value
        assert sum(a)==sum(b)
        result.append(sum(a))
        for p,v in zip(axis,a):
            p.append(v)
        for p,v in zip(diag,b):
            p.append(v)
    return tuple(result)

def leading(values,s,step):
    diff=sum((-1)**(s+1-j)*comb(s+1,j)*values[j] for j in range(s+2))
    return (-1)**(s-1)*Fraction(diff,step**(s+1)*s*(s+1))

def coefficients(s0=9,offset=1,step=None,verbose=False):
    if step is None: step=2**((s0-1)//2)
    assert step % (2**((s0-1)//2))==0
    data=[]
    for j in range(s0+2):
        n=offset+step*j
        row=board(n,s0)
        data.append(row)
        if verbose: print(n,*row[1:],flush=True)
    ans=[None]
    for s in range(1,s0+1):
        ans.append(leading([row[s] for row in data],s,step))
        if s<len(KNOWN): assert ans[s]==KNOWN[s]
    return ans

if __name__=='__main__':
    import sys
    s0=int(sys.argv[1]) if len(sys.argv)>1 else 9
    results=coefficients(s0,verbose=True)
    for s,c in enumerate(results[1:],1):
        print('s =',s, '  c =',c,'  [n^(s+1)] P_s =',abs(c)/factorial(s-1))
