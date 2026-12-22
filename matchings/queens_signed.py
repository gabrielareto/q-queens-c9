"""Nonrecursive sign formula. Arbitrary holes, integer arithmetic, Python >= 3.10.
Uses one group for each diagonal family (the first complexity bound).
"""
from functools import lru_cache
from math import comb, factorial, prod
from itertools import combinations
from queens_exact import axis_pairs, multiplicity


def kraw(m, w, i):
    return sum((-1)**s * comb(w,s) * comb(m-w,i-s)
               for s in range(max(0,i-m+w),min(i,w)+1))


@lru_cache(None)
def sign_weights(m,j):
    """Fourier coefficients of P_j(w) on the Boolean cube, scaled by den."""
    r=j//2
    den=(1 << (m+r))*factorial(r)
    p=[prod(w-j+2*t for t in range(1,r+1)) for w in range(m+1)]
    nums=[sum(kraw(m,i,w)*p[w] for w in range(m+1)) for i in range(r+1)]
    for w in range(j,-1,-2):
        check=sum(nums[i]*kraw(m,w,i) for i in range(r+1))
        if check!=den*int(w==j):
            raise ArithmeticError("incorrect sign interpolation")
    return den,nums


def color_limit(n, k=None):
    """Upper bound on a single color class in a legal queen placement."""
    if k==n:
        return max(j for j in range(n+1) if 3*(2*j-n)**2 <= n*n+2)
    return max(j for j in range(n+1) if j*j+3*n*j <= 3*n*n+1)


def matchings(edges,cap):
    if not edges:
        return [1]
    left={u for u,v in edges}
    right={v for u,v in edges}
    if len(left)<len(right):
        edges=[(v,u) for u,v in edges]
        left,right=right,left
    ix={v:i for i,v in enumerate(sorted(right))}
    adj={u:0 for u in left}
    for u,v in edges:
        adj[u]|=1<<ix[v]
    masks=tuple((a,a.bit_count()) for a in adj.values())
    m=len(right)
    cap=min(m,cap)
    # Use balanced base-B digits so that signed coefficients do not cause carries.
    width=1+len(left)*(m+1).bit_length()
    half=1<<(width-1)
    digit=(1<<width)-1
    weights=[sign_weights(m,j) for j in range(cap+1)]
    ans=[0]*(cap+1)
    for i in range(cap//2+1):
        layer=[0]*(cap+1)
        for subset in combinations(range(m),i):
            neg=sum(1<<v for v in subset)
            x=1
            for mask,degree in masks:
                s=degree-2*(mask&neg).bit_count()
                if s:
                    x*=1+(s<<width)
            for j in range(cap+1):
                a=((x+half)&digit)-half
                layer[j]+=a
                x=(x-a)>>width
        for j in range(2*i,cap+1):
            ans[j]+=layer[j]*weights[j][1][i]
    for j in range(cap+1):
        ans[j],rem=divmod(ans[j],weights[j][0])
        if rem or ans[j]<0:
            raise ArithmeticError("invalid matching number")
    return ans


def signed_queens(n, allowed=None, full_only=True, symmetry=True):
    """Count complete solutions, or return the entire row when full_only=False."""
    if not isinstance(n,int) or n<0:
        raise ValueError("invalid board size")
    if allowed is not None:
        allowed=set(allowed)
        if any(not (0<=i<n and 0<=j<n) for i,j in allowed):
            raise ValueError("cell outside board")
        symmetry=False
    cap=color_limit(n,n if full_only else None)
    Q=[1]+[0]*n
    weights=[[multiplicity(n,r,k) for k in range(n+1)] for r in range(n+1)]
    for R,C,mult in axis_pairs(n,symmetry):
        colors=([],[])
        for i in range(n):
            if R>>i&1:
                for j in range(n):
                    if (C>>j&1) and (allowed is None or (i,j) in allowed):
                        colors[(i+j)&1].append((i-j,i+j))
        a,b=[matchings(edges,cap) for edges in colors]
        r,c=R.bit_count(),C.bit_count()
        for k in range(n if full_only else max(r,c),min(n,len(a)+len(b)-2)+1):
            total=sum(a[i]*b[k-i] for i in range(max(0,k+1-len(b)),min(k+1,len(a))))
            Q[k]+=mult*weights[r][k]*weights[c][k]*total
    return Q[n] if full_only else tuple(Q)


if __name__=="__main__":
    import sys
    for a in sys.argv[1:] or ["8"]:
        n=int(a)
        print(n,signed_queens(n))
