"""Verification with twelve explicit states, polygon clipping and path lengths."""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import product as allpairs
from math import factorial
import sys
from polygons import O,I,H,Boundary,inc,canon,clip,box,product,affine_pow,build,mass

@lru_cache(maxsize=48000)
def primitive(a,b,P,c,d,Q):
    # F(x,u)=P(x,u) above u=a*x+b. Expand the second kernel from
    # positive infinity, so its integrated contribution has a minus sign.
    terms=defaultdict(int)
    for (i,p),s in P:
        for (j,q),t in Q:
            terms[i,j,p+q+1]+=s*t
    out=defaultdict(int)
    for (i,j,e),val in terms.items():
        v=val/e
        for t,w in affine_pow(a,b,e):out[i+t,j]+=v*w
        for t,w in affine_pow(c,d,e):out[i,j+t]-=v*w
    return canon(out)

def join(F,G):
    result=Boundary()
    for x0,x1,a,b,p in F:
        for y0,y1,c,d,q in G:
            # Intersect a rectangle in the endpoints with c*y+d > a*x+b.
            if a==0 and c==0 and b>=d:continue
            region=clip(box(x0,x1,y0,y1),-a,c,d-b)
            if not region: continue
            B=primitive(a,b,p,c,d,q)
            if B:result.polygon(region,B)
    return result.freeze()

@lru_cache(maxsize=32000)
def int_over_line(p,a,b):
    # Integral from 0 to a*x+b, stored as a polynomial in x.
    result=defaultdict(int)
    for (i,j),v in p:
        for t,w in affine_pow(a,b,j+1):
            result[i+t]+=v*w/(j+1)
    return canon(result)

@lru_cache(maxsize=50000)
def prod(P,Q):
    return product(P,Q)

def overlap(F,G):
    # Reconstruct both kernels on each open trapezoid and integrate FG.
    xs=sorted({x for K in (F,G) for ev in K for x in ev[:2]})
    total=O
    for x0,x1 in zip(xs,xs[1:]):
        lines=defaultdict(list)
        for tag,K in enumerate([F,G]):
            for l,r,a,b,p in K:
                if l<=x0 and r>=x1:lines[a,b].append((tag,p))
        cuts={x0,x1}
        for a,b in lines:
            for c,d in lines:
                if a<c:
                    x=(d-b)/(a-c)
                    if x0<x<x1:cuts.add(x)
        cuts=sorted(cuts)
        for l,r in zip(cuts,cuts[1:]):
            X=(l+r)/2
            order=sorted(lines,key=lambda h:h[0]*X+h[1])
            f,g=defaultdict(int),defaultdict(int)
            k=defaultdict(int)
            for i,L in enumerate(order):
                for tag,p in lines[L]:inc((f,g)[tag],p)
                if i+1==len(order):break
                A,B=canon(f),canon(g)
                if not A or not B:continue
                T=prod(A,B)
                inc(k,int_over_line(T,*order[i+1]))
                inc(k,int_over_line(T,*L),-1)
            for j,c in k.items():
                if c:total+=c*(r**(j+1)-l**(j+1))/(j+1)
    return total

# First two directions: x and y, with signs. Last two directions:
# x+y and x-y, with signs and a parity bit. The weight belongs to
# the intermediate state, not the edge between consecutive states.
states=[(d,e,r) for d in range(4) for e in [1,-1] for r in ([0,1] if d>=2 else [None])]
Z=range(len(states))
pairs=list(allpairs(Z,repeat=2))
weight=[I if d<2 else H for d,e,r in states]
def key(i,j):
    a,e,r=states[i]; b,f,s=states[j]
    if a==b:return None
    if max(a,b)<2:return 'A'
    if min(a,b)>=2:return 'D' if r==s else None
    sign=e*f*(-1 if {a,b}=={1,3} else 1)
    c='P' if sign==1 else 'M'
    return c if a<2 else c.lower()

def all_traces(N,inputs,verbose=False):
    # Only cache equality of actual kernels or identical sums of them.
    # No decomposition into symmetry sectors or logarithmic derivative.
    bank=[()]; index={():0}
    def store(K):
        if K not in index:
            index[K]=len(bank)
            bank.append(K)
        return index[K]
    @lru_cache(None)
    def glued(s,t):
        return store(join(bank[s],bank[t]))
    @lru_cache(None)
    def mixed(terms):
        b=Boundary()
        for (s,t),n in terms:
            b.merge(bank[glued(s,t)],n)
        return store(b.freeze())
    @lru_cache(None)
    def energy(s,t):
        return overlap(bank[s],bank[t])
    pm={}
    for d in range(1,N):
        raw={n:store(K) for n,K in inputs[d].items()}
        pm[1,d]={(i,j):raw.get(key(i,j),0) for i,j in pairs}

    for length in range(2,(N+1)//2+1):
        for d in range(length,N-length+2):
            # In a trace, a length l path is paired with length l-1 or l.
            P={}
            for i,j in pairs:
                s=Counter()
                for r in range(1,d-length+2):
                    A,B=pm[length-1,d-r],pm[1,r]
                    for u in Z:
                        if A[i,u] and B[j,u]:
                            s[A[i,u],B[j,u]]+=weight[u]
                P[i,j]=mixed(tuple(sorted(s.items())))
            pm[length,d]=P
            if verbose:print('path',length,d,len(bank),glued.cache_info().currsize,flush=True)
    total=defaultdict(int)
    for m in range(2,N+1):
        a,b=m//2,m-m//2
        for d in range(m,N+1):
            terms=Counter()
            for u in range(a,d-b+1):
                X,Y=pm[a,u],pm[b,d-u]
                for i,j in pairs:
                    if X[i,j] and Y[i,j]:
                        terms[tuple(sorted((X[i,j],Y[i,j])))]+=weight[i]*weight[j]
            trace=sum(w*energy(*t) for t,w in terms.items())
            total[d,m]=(-1)**d * factorial(d)*trace/(8 if m==2 else 2*m)
        if verbose:print('length',m,total[N,m],energy.cache_info().currsize,flush=True)
    return total

if __name__=='__main__':
    N=int(sys.argv[1]) if len(sys.argv)>1 else 9
    if not __debug__ or N<2:raise ValueError("Use assertions and N >= 2")
    B,A,D=build(N-1)
    result=all_traces(N,B)
    print('k  c(k,1)   length=2,...,k')
    for k in range(2,N+1):
        row=[result[k,m] for m in range(2,k+1)]
        print(k,sum(row),*row)
