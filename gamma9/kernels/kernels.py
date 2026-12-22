"""Piecewise-polynomial cycle kernels. Python 3, rational arithmetic only."""
from fractions import Fraction as Q
from math import comb, factorial
from functools import lru_cache
from collections import defaultdict
from itertools import combinations
import volumes as vol

half, one, zero = Q(1,2), Q(1), Q(0)
Z=(zero,zero)
ONE={(0,0):one}

def addto(P,R,c=1):
    for ij,v in R.items():
        a=P.get(ij,0)+(v if c==1 else -v if c==-1 else v*c)
        if a: P[ij]=a
        else: P.pop(ij,None)

def product(P,R):
    C={}
    vol.accumulate(C,P,R)
    return {i:c for i,c in C.items() if c}

def atom(p):return tuple(sorted(p.items()))

class Events:
    """One event starts or ends a polynomial jump across y = a*x + b."""
    def __init__(self):
        self.data=defaultdict(lambda:defaultdict(dict))
    def mark(self,x0,x1,line,P,c=1):
        if x1<=x0 or not P:return
        d=self.data[line]
        addto(d[x0],P,c)
        addto(d[x1],P,-c)
    def extend(self,K,c=1):
        for x0,x1,L,p in K:
            self.mark(x0,x1,L,dict(p),c)
    def jumps(self):
        out=[]
        for L,changes in self.data.items():
            prev=None
            acc={}
            for x,delta in sorted(changes.items()):
                if not delta:continue
                if acc: out.append((prev,x,L,atom(acc)))
                addto(acc,delta)
                prev=x
            assert not acc
        return tuple(sorted(out))

def scale(K,a):
    if a==1: return K
    if not a:return ()
    return tuple((l,r,s,tuple((ij,c*a) for ij,c in p)) for l,r,s,p in K)

def add(*terms):
    E=Events()
    for K,c in terms:E.extend(K,c)
    return E.jumps()

def value(L,x):
    return L[0]*x+L[1]

def splits(l,r,lines):
    points={l,r}
    for (a,b),(c,d) in combinations(lines,2):
        if a!=c:
            t=(d-b)/(a-c)
            if l<t<r:points.add(t)
    return sorted(points)

def consecutive(a):
    for l,r in zip(a,a[1:]):
        if l<r: yield l,r,(l+r)/2

def profiles(N):
    A=[vol.constant(half)]
    D=[vol.constant(one)]
    for j in range(1,N+1):
        a,b=vol.project(A,D,False),vol.project(A,D,True)
        assert vol.integral(a)==vol.integral(b)
        A.append(a);D.append(b)
    return A,D

def initial(A,D,xmax,ymax,xform,yform):
    """Kernels of zH in two line coordinates. Output degree j = 1..len(A)."""
    N=len(A)
    a,b=map(Q,xform)
    c,d=map(Q,yform)
    forms=[(A,a,b),(A,c,d),(D,a+c,b+d),(D,a-c,b-d)]
    vertical={zero,xmax}
    curves={Z,(zero,ymax)}
    for F,i,j in forms:
        for B in F:
            for l,h,_ in B:
                for t in (l,h):
                    if j: curves.add((-i/j,t/j))
                    elif 0<t/i<xmax:vertical.add(t/i)
    def active(v):
        return [s for s in curves if 0<=value(s,v)<=ymax]
    vertical.update(splits(zero,xmax,curves))
    E=[Events() for j in range(N+1)]
    for l,r,x in consecutive(sorted(vertical)):
        lines=sorted(active(x),key=lambda s:value(s,x))
        for lo,hi in zip(lines,lines[1:]):
            y=(value(lo,x)+value(hi,x))/2
            if abs(a*x+b*y)>half or abs(c*x+d*y)>half:continue
            pp=[[vol.expand(vol.at(fn,i*x+j*y),i,j) for fn in F] for F,i,j in forms]
            # Convolution of the four line profiles, only once per region.
            H=[ONE]+[{} for _ in range(N-1)]
            for f in pp:
                H2=[{} for _ in range(N)]
                for m in range(N):
                    for h in range(m+1):
                        vol.accumulate(H2[m],H[m-h],f[h])
                H=H2
            for j,P in enumerate(H,1):
                E[j].mark(l,r,lo,P)
                E[j].mark(l,r,hi,P,-1)
    return [ev.jumps() for ev in E]

def raw(N):
    A,D=profiles(N-1)
    AA=initial(A,D,half,half,(1,0),(0,1))
    DD=initial(A,D,one,one,(half,half),(half,-half))
    AP=initial(A,D,half,one,(1,0),(-1,1))
    AM=initial(A,D,half,one,(1,0),(-1,-1))
    PA=initial(A,D,one,half,(0,1),(1,-1))
    MA=initial(A,D,one,half,(0,1),(-1,-1))
    ans=[]
    for j in range(N+1):
        ans.append(dict(A=scale(AA[j],2),D=DD[j],
                    P=add((AP[j],1),(AM[j],1)),Q=add((PA[j],1),(MA[j],1)),
                    S=add((AP[j],1),(AM[j],-1)),T=add((PA[j],1),(MA[j],-1))))
    return ans

@lru_cache(maxsize=131072)
def integral_poly(L,P,U,R):
    """- integral_{L(x)}^{U(y)} P(x,u) R(y,u) du."""
    out=defaultdict(int)
    for (i,p),a in P:
        for (j,q),b in R:
            e=p+q+1
            v=a*b/e
            for t,w in vol.power(e,*L):out[i+t,j]+=v*w
            for t,w in vol.power(e,*U):out[i,j+t]-=v*w
    return {k:x for k,x in out.items() if x}

def compose(E,F,G,c=1):
    """Add c*F G^t to E. G is represented from the opposite end of the u interval."""
    for x0,x1,L,P in F:
        for y0,y1,U,R in G:
            if min(value(L,x0),value(L,x1))>=max(value(U,y0),value(U,y1)):
                continue
            B=integral_poly(L,P,U,R)
            if not B:continue
            low=(zero,y0);high=(zero,y1)
            if U[0]:
                cut=(L[0]/U[0],(L[1]-U[1])/U[0])
                for a,b,x in consecutive(splits(x0,x1,[low,high,cut])):
                    t=value(cut,x)
                    if U[0]>0:
                        if t>=y1:continue
                        lo,hi=(low if t<=y0 else cut),high
                    else:
                        if t<=y0:continue
                        lo,hi=low,(high if t>=y1 else cut)
                    E.mark(a,b,lo,B,c)
                    E.mark(a,b,hi,B,-c)
            else:
                for a,b,x in consecutive(splits(x0,x1,[L,U])):
                    if value(L,x)<U[1]:
                        E.mark(a,b,low,B,c)
                        E.mark(a,b,high,B,-c)

def inner(F,G):
    """Double integral of F(x,u)*G(x,u), evaluated on jumps."""
    ans=zero
    for a,b,L,P in F:
        for c,d,U,R in G:
            x0=max(a,c);x1=min(b,d)
            if x1<=x0:continue
            for l,r,x in consecutive(splits(x0,x1,[L,U])):
                if value(L,x)>=value(U,x):continue
                for (i,j),v in integral_poly(L,P,U,R).items():
                    e=i+j+1
                    ans+=v*(r**e-l**e)/e
    return ans
