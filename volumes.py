"""Independent continuous evaluation of the leading term by exact integration.
No Ehrhart interpolation, no chessboard samples and no external files.
All line functions are piecewise polynomials in the location of their line.
"""
from fractions import Fraction as R
from math import comb, factorial
from functools import lru_cache

H=R(1,2)
ONE=(R(1),)
def constant(radius):
    return ((-radius,radius,ONE),)

def at(line,v):
    for l,r,poly in line:
        if l<v<r:
            return poly
    raise ValueError((line,v))

def integer_power(x,j):
    return x**j if j else 1

@lru_cache(None)
def expand(p,a,b):
    # p(a*v+b*u)
    return {(i,j-i):c*comb(j,i)*integer_power(a,i)*integer_power(b,j-i)
            for j,c in enumerate(p) if c for i in range(j+1)
            if (a or i==0) and (b or j==i)}

def product_term(polys,r):
    # [z^r] of four bivariate series, with coefficients in Q[v,u].
    pairs=[]
    for f,g in ((polys[0],polys[1]),(polys[2],polys[3])):
        terms=[]
        for t in range(r+1):
            o={}
            for i in range(t+1):
                accumulate(o,f[i],g[t-i])
            terms.append({ij:c for ij,c in o.items() if c})
        pairs.append(terms)
    out={}
    for i in range(r+1): accumulate(out,pairs[0][i],pairs[1][r-i])
    return out

def accumulate(out,a,b):
    for (i,j),c in a.items():
        for (k,l),d in b.items():
            ij=(i+k,j+l)
            out[ij]=out.get(ij,0)+c*d

@lru_cache(None)
def power(m,a,b):
    return [(i,comb(m,i)*a**i*b**(m-i)) for i in range(m+1)
            if (a or i==0) and (b or m==i)]

def integrate(out,p,bound,sign):
    # Integral from u=0 to u=alpha*v+beta, with the indicated sign.
    for (i,j),c in p.items():
        if not c: continue
        factor=R(sign*c,j+1)
        for t,v in power(j+1,*bound): out[i+t]+=v*factor

def project(A,D,diagonal):
    # v>=0 is the fixed line, u is a free Cartesian coordinate.
    r=len(A)-1
    if diagonal: # x=u, y=u-v
        factors=((D,1,0),(A,0,1),(A,-1,1),(D,-1,2))
        left=(R(1),-H)
        radius=R(1)
    else: # x=v, y=u
        factors=((A,1,0),(A,0,1),(D,1,-1),(D,1,1))
        left=(R(0),-H)
        radius=H
    right=(R(0),H)
    cuts={R(0),radius}
    curves={left,right}
    for terms,a,b in factors:
        for f in terms:
            for l,h,_ in f:
                for t in (l,h):
                    if b:
                        curves.add((R(-a,b),t/b))
                    elif 0<t<radius: cuts.add(t)
    for a,b in curves:
        for c,d in curves:
            if a!=c:
                t=(d-b)/(a-c)
                if 0<t<radius: cuts.add(t)
    cuts=sorted(cuts)
    pieces=[]
    for l,h in zip(cuts,cuts[1:]):
        v=(l+h)/2
        lines=sorted(curves,key=lambda line:line[0]*v+line[1])
        part=lines[lines.index(left):lines.index(right)+1]
        assert len(part)>=2
        coeff=[R(0)]*(r+2)
        for lower,upper in zip(part,part[1:]):
            u=((lower[0]+upper[0])*v+lower[1]+upper[1])/2
            pulled=[[expand(at(f,a*v+b*u),a,b) for f in terms]
                    for terms,a,b in factors]
            poly=product_term(pulled,r)
            assert all(i+j<=r for (i,j),c in poly.items() if c)
            integrate(coeff,poly,upper,1)
            integrate(coeff,poly,lower,-1)
        if pieces and pieces[-1][2]==tuple(coeff):
            l=pieces.pop()[0]
        pieces.append((l,h,tuple(coeff)))
    refl=[(-h,-l,tuple((-1)**i*c for i,c in enumerate(p))) for l,h,p in reversed(pieces)]
    return tuple(refl+pieces)

def integral(f):
    return sum(c*(h**(i+1)-l**(i+1))/(i+1)
               for l,h,p in f for i,c in enumerate(p))

def continuous(order=9,verbose=False):
    A=[constant(H)]
    D=[constant(R(1))]
    ans=[None]
    for s in range(1,order+1):
        a,b=project(A,D,False),project(A,D,True)
        A.append(a)
        D.append(b)
        value=integral(a)
        assert value==integral(b)
        ans.append((-1)**(s-1)*factorial(s-1)*value)
        if verbose:
            print(s,len(a)//2,len(b)//2,value,ans[-1],flush=True)
    return ans
if __name__=='__main__':
    import sys
    continuous(int(sys.argv[1]) if len(sys.argv)>1 else 9,True)
