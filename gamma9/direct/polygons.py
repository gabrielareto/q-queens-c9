"""Exact polygons, including an alternate computation of the tree profiles.
A kernel is a sum of jumps 1[x0<x<x1, y>a*x+b] P(x,y).
The boundary of every polygon is counterclockwise. Width-zero edges do not
affect integrals. All coefficients and coordinates are rational.
"""
from fractions import Fraction as F
from collections import defaultdict
from functools import lru_cache
from math import comb

O=F(0); I=F(1); H=F(1,2)
ONE=(((0,0),I),)
def box(l,r,a,b):
    return ((l,a),(r,a),(r,b),(l,b))

def clip(poly,A,B,C):
    # Intersect a convex polygon with A*x+B*y+C >= 0.
    if not poly: return ()
    out=[]
    x,y=poly[-1]; h=A*x+B*y+C
    for X,Y in poly:
        k=A*X+B*Y+C
        if h*k<0:
            s=h/(h-k)
            out.append((x+(X-x)*s,y+(Y-y)*s))
        if k>=0:out.append((X,Y))
        x,y,h=X,Y,k
    return tuple(out) if len(out)>=3 else ()

def canon(p):
    return tuple(sorted((ij,v) for ij,v in p.items() if v))
def inc(target,p,c=I):
    for ij,v in p:
        target[ij]+=c*v
def product(p,q):
    f=defaultdict(int)
    for (a,b),c in p:
        for (u,v),w in q:
            f[a+u,b+v]+=c*w
    return canon(f)
def edges(poly):
    X,Y=poly[-1]
    for x,y in poly:
        if x!=X:
            a=(y-Y)/(x-X)
            yield min(x,X),max(x,X),a,y-a*x,1 if x>X else -1
        X,Y=x,y
class Boundary:
    def __init__(self):
        self.map=defaultdict(lambda:defaultdict(lambda:defaultdict(int)))
    def put(self,l,r,a,b,p,sign):
        line=self.map[a,b]
        inc(line[l],p,sign)
        inc(line[r],p,-sign)
    def polygon(self,poly,p,sign=1):
        for l,r,a,b,orient in edges(poly):
            self.put(l,r,a,b,p,sign*orient)
    def merge(self,kernel,weight):
        for l,r,a,b,p in kernel:
            self.put(l,r,a,b,p,weight)
    def freeze(self):
        ans=[]
        for (a,b),changes in sorted(self.map.items()):
            val=defaultdict(int)
            last=None
            for x,h in sorted(changes.items()):
                if not any(h.values()):continue
                f=canon(val)
                if f:ans.append((last,x,a,b,f))
                for ij,c in h.items():val[ij]+=c
                last=x
            assert not canon(val)
        return tuple(ans)

@lru_cache(None)
def affine_pow(a,b,d):
    return tuple((i,comb(d,i)*a**i*b**(d-i)) for i in range(d+1)
                 if (a or i==0) and (b or i==d))

def project(kernels):
    # Integrate over the second variable by parts. The zero extension
    # vanishes at both infinities. One interval partition covers each sign.
    changes=defaultdict(lambda:defaultdict(int))
    for kernel in kernels:
        for l,r,a,b,p in kernel:
            for (i,j),v in p:
                for t,c in affine_pow(a,b,j+1):
                    w=v*c/(j+1)
                    changes[l][i+t]-=w
                    changes[r][i+t]+=w
    vals=defaultdict(int);start=O;ans=[]
    for x,delta in sorted(changes.items()):
        if not any(delta.values()):continue
        if x>start:ans.append((start,x,canon(vals)))
        for i,q in delta.items():vals[i]+=q
        start=x
    assert not canon(vals)
    return tuple(ans)

# Types of raw kernels for nonnegative absolute values of the line labels.
# X=x, Y=y, U=x+y, V=x-y. Values (X,Y) map to a board point.
GEOMETRY={
 'A':(H,H,(I,O),(O,I)),
 'D':(I,I,(H,H),(H,-H)),
 'P':(H,I,(I,O),(-I,I)),
 'M':(H,I,(I,O),(-I,-I)),
 'p':(I,H,(O,I),(I,-I)),
 'm':(I,H,(O,I),(-I,-I)),
}
def squares(name,A,D):
    width,height,u,v=GEOMETRY[name]
    forms=[(A,u),(A,v),(D,(u[0]+v[0],u[1]+v[1])),
           (D,(u[0]-v[0],u[1]-v[1]))]
    poly=box(O,width,O,height)
    for a,b in (u,v):
        poly=clip(clip(poly,a,b,H),-a,-b,H)
    # Subdivide at every knot of every profile. Determine the piece by
    # the centroid of the vertices, which is an interior point.
    regions=[poly]
    for profiles,(a,b) in forms:
        cuts=set()
        for row in profiles:
            for l,r,w in row:
                if l:cuts.update((l,-l))
        cuts.add(O)
        for t in sorted(cuts):
            new=[]
            for piece in regions:
                vals=[a*x+b*y for x,y in piece]
                if min(vals)<t<max(vals):
                    new.extend([clip(piece,a,b,-t),clip(piece,-a,-b,t)])
                else:new.append(piece)
            regions=new
    N=len(A)
    out=Boundary()
    for piece in regions:
        x=sum(p[0] for p in piece)/len(piece)
        y=sum(p[1] for p in piece)/len(piece)
        pp=[ONE]+[()]*(N-1)
        for profiles,(a,b) in forms:
            z=a*x+b*y
            if z<0:a,b,z=-a,-b,-z
            terms=[]
            for row in profiles:
                f=next(coeff for l,r,coeff in row if l<z<r)
                g=tuple(((i,n-i),c*k) for n,c in f for i,k in affine_pow(a,b,n))
                terms.append(g)
            fresh=[]
            for d in range(N):
                val=defaultdict(int)
                for j in range(d+1):inc(val,product(pp[j],terms[d-j]))
                fresh.append(canon(val))
            pp=fresh
        out.polygon(piece,pp[-1])
    return out.freeze()

def build(degree):
    A=[((O,H,((0,I),)),)]
    D=[((O,I,((0,I),)),)]
    out=[{}]
    for j in range(1,degree+1):
        row={key:squares(key,A,D) for key in GEOMETRY}
        a=project([row['A'],row['A']])
        b=project([row['P'],row['M']])
        d=project([row['p'],row['m']])
        e=project([row['D']])  # two signs and the half density of diagonals
        assert a==b and d==e and a[0][0]==d[0][0]==O and a[-1][1]==H and d[-1][1]==I
        A.append(a);D.append(d)
        out.append(row)
    return out,A,D

def mass(row):
    return sum(c*(r**(i+1)-l**(i+1))/(i+1) for l,r,p in row for i,c in p)*2

if __name__=='__main__':
    from math import factorial
    B,A,D=build(10)
    for k in range(1,len(A)):
        x=mass(A[k])
        assert x==mass(D[k])
        print(k,(-1)**(k-1)*factorial(k-1)*x)
