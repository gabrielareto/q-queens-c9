"""Finite audit of the combinatorial reduction. No polytope integration.
python3 finite.py 5 visits all connected systems of rank k, for 2 <= k <= 5.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import product, combinations
from math import gcd, factorial
from functools import lru_cache
import sys

def partitions(k):
    if k==0:
        yield ()
        return
    for p in partitions(k-1):
        for i,b in enumerate(p):
            yield p[:i]+(b+(k-1,),)+p[i+1:]
        yield p+((k-1,),)

def prim(a):
    g=gcd(*a)
    if g==0:return a
    if next(x for x in a if x)<0:g=-g
    return tuple(x//g for x in a)

def reduce_row(R,a):
    for i,b in R:
        if a[i]:
            a=tuple(b[i]*x-a[i]*y for x,y in zip(a,b))
    return prim(a)

def insert(R,a):
    a=reduce_row(R,a)
    if not any(a):return R
    i=next(i for i,v in enumerate(a) if v)
    v=tuple((j,prim(tuple(a[i]*x-b[i]*y for x,y in zip(b,a))) if b[i] else b) for j,b in R)
    return tuple(sorted(v+((i,a),)))

def flats(k):
    # The four colours are x, y, x+y, x-y. Each block gives a star.
    normals=[(1,0),(0,1),(1,1),(1,-1)]
    pairs=list(combinations(range(k),2))
    eq={}
    for d,normal in enumerate(normals):
        for i,j in pairs:
            eq[d,i,j]=tuple(((u==i)-(u==j))*v for u in range(k) for v in normal)
    choices=[]
    for p in partitions(k):
        w=1;links=set();stars=[]
        for b in p:
            w*=(-1)**(len(b)-1)*factorial(len(b)-1)
            links.update(combinations(b,2))
            stars.extend((b[0],j) for j in b[1:])
        choices.append((w,tuple(stars),links))
    @lru_cache(None)
    def connected(links):
        seen={0}
        for _ in range(k-1):
            for i,j in links:
                if i in seen or j in seen:seen.update((i,j))
        return len(seen)==k

    full=Counter();cut=Counter();witness={};hist=Counter()
    def visit(d,R,edges,links,doubled,w):
        if d==4:
            if len(R)!=k or not connected(links):return
            hist[len(edges)]+=1
            full[R]+=2*w
            if len(edges)==k:
                cut[R]+=(1 if doubled else 2)*w
                witness[R]=edges
            return
        if d==3 and len(R)==k:
            if not connected(links):return
            # Any additional equation has to lie in the current row space.
            # A row a not in the span would raise the rank above k.
            allowed={(i,j) for i,j in pairs if not any(reduce_row(R,eq[d,i,j]))}
            for z,stars,L in choices:
                if L<=allowed:
                    visit(d+1,R,edges+tuple((d,i,j) for i,j in stars),links|L,
                          doubled or bool(links & L),w*z)
            return
        for z,stars,L in choices:
            if len(R)+len(stars)+(3-d)*(k-1)<k:continue
            if d==3 and not connected(links|L):continue
            V=R
            for i,j in stars:
                V=insert(V,eq[d,i,j])
                if len(V)>k:break
            if len(V)<=k:
                visit(d+1,V,edges+tuple((d,i,j) for i,j in stars),links|L,
                      doubled or bool(links & L),w*z)
    visit(0,(),(),frozenset(),False,1)
    assert set(full)==set(cut)==set(witness) and full==cut
    assert all(v%2==0 and v*(-1)**k>0 for v in full.values())
    return [(v//2,witness[key]) for key,v in full.items()],dict(sorted(hist.items()))

def board_count(k,n,weights):
    # One bit per labelled tuple of cells. Intersections do not restrict
    # additional equalities in a tuple. Compute E_A only once per flat.
    cells=[(x,y,x+y,x-y) for x,y in product(range(n),repeat=2)]
    M=len(cells)**k
    tags=[(d,i,j) for d in range(4) for i,j in combinations(range(k),2)]
    data={t:bytearray((M+7)//8) for t in tags}
    for b,a in enumerate(product(cells,repeat=k)):
        idx,mask=b//8,1<<(b%8)
        for t in tags:
            d,i,j=t
            if a[i][d]==a[j][d]:data[t][idx]|=mask
    masks={t:int.from_bytes(arr,'little') for t,arr in data.items()}
    result=0
    for v,E in weights:
        B=masks[E[0]]
        for e in E[1:]:B&=masks[e]
        result+=v*B.bit_count()
    return result

def finite_trace(k,n):
    # Independent evaluation from the matrix of actual board lines.
    cell=[(x,n+y,2*n+x+y,5*n-2+x-y) for x,y in product(range(n),repeat=2)]
    s=6*n-2
    W=[[1]+[0]*(k-1) for _ in range(s)]
    M=[None]
    for j in range(1,k):
        A=[[0]*s for _ in range(s)]
        for lines in cell:
            terms=[1]+[0]*(j-1)
            for d in lines:
                terms=[sum(terms[i]*W[d][a-i] for i in range(a+1)) for a in range(j)]
            for a in lines:
                W[a][j]+=terms[-1]
                for b in lines:
                    if b!=a:A[a][b]=terms[-1]
        M.append(A)
    ans=Q(0)
    for m in range(2,k+1):
        S=0
        for c in combinations(range(1,k),m-1):
            d=[v-u for u,v in zip((0,)+c,c+(k,))]
            a=M[d[0]]
            for j in d[1:-1]:
                a=[[sum(x*y for x,y in zip(row,col)) for col in M[j]] for row in a]
            S+=sum(x*y for row,col in zip(a,M[d[-1]]) for x,y in zip(row,col))
        ans+=Q(S,8 if m==2 else 2*m)
    return ans*factorial(k)*(-1)**k

def test(k):
    weights,hist=flats(k)
    results=[]
    for n in (1,2,3):
        v=board_count(k,n,weights)
        assert v==finite_trace(k,n)
        results.append(v)
    print('k',k,'systems by number of edges',hist,'flats',len(weights),
          'R_k(1),R_k(2),R_k(3)',*results,flush=True)
if __name__=='__main__':
    if not __debug__:raise SystemExit('Run without -O')
    end=int(sys.argv[1]) if len(sys.argv)>1 else 4
    if not 2<=end<=5:raise SystemExit('Choose k from 2 to 5')
    for k in range(2,end+1):test(k)
