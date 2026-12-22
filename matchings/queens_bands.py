"""Small-board reference for the banded formula. Python >= 3.10.
No search tree over queen placements. B=128 is for the asymptotic proof.
The polynomial factors can be very large. Use B=2 or 3 for experiments.
"""
from itertools import product, combinations
from math import prod
from collections import defaultdict
from queens_exact import axis_pairs, multiplicity
from queens_signed import sign_weights, color_limit


def mask_stream(groups, sizes):
    """Cartesian product of combination iterators, without materializing the pools."""
    def choices(g):
        return combinations(groups[g],sizes[g])
    its=[choices(g) for g in range(len(groups))]
    current=[next(it) for it in its]
    while True:
        yield sum(1<<v for subset in current for v in subset)
        for g in range(len(groups)):
            try:
                current[g]=next(its[g])
                break
            except StopIteration:
                its[g]=choices(g)
                current[g]=next(its[g])
        else:
            return


def signed_coeff(adj,upper,lower,neg):
    """Multiply the linear factors, retaining exponents <= the requested ones."""
    target=upper+lower
    b=len(upper)
    z=(0,)*(2*b)
    poly={z:1}
    for g,neighbors in adj:
        if upper[g]==0:
            continue
        sums=[mask.bit_count()-2*(neg&mask).bit_count() for mask in neighbors]
        out=defaultdict(int,poly)
        for exp,value in poly.items():
            if exp[g]==upper[g]:
                continue
            for h,s in enumerate(sums):
                if s and exp[b+h]<lower[h]:
                    new=list(exp)
                    new[g]+=1
                    new[b+h]+=1
                    out[tuple(new)]+=s*value
        poly=out
    return poly.get(target,0)


def matching_count(edges,ua,va,n,b):
    band=lambda v: b*abs(v)//n
    us=sorted({u for u,v in edges})
    vs=sorted({v for u,v in edges})
    vg=[tuple(i for i,v in enumerate(vs) if band(v)==h) for h in range(b)]
    ix={v:i for i,v in enumerate(vs)}
    masks={u:[0]*b for u in us}
    for u,v in edges:
        masks[u][band(v)]|=1<<ix[v]
    adj=[(band(u),masks[u]) for u in us]
    numbers=[sign_weights(len(group),c) for group,c in zip(vg,va)]
    denom=prod(w[0] for w in numbers)
    num=0
    for sizes in product(*(range(1+c//2) for c in va)):
        weight=prod(w[1][r] for w,r in zip(numbers,sizes))
        if not weight:
            continue
        num+=weight*sum(signed_coeff(adj,ua,va,mask)
                        for mask in mask_stream(vg,sizes))
    q,rem=divmod(num,denom)
    if rem or q<0:
        raise ArithmeticError("invalid coefficient")
    return q


def profiles(values,n,b,cap):
    counts=[0]*b
    for d in set(values):
        counts[b*abs(d)//n]+=1
    out=defaultdict(list)
    for p in product(*(range(u+1) for u in counts)):
        if sum(p)<=cap:
            out[sum(p)].append((sum(i*i*t for i,t in enumerate(p)),p))
    return out


def band_matchings(edges,n,b,full_only):
    cap=color_limit(n,n if full_only else None)
    a=profiles((u for u,v in edges),n,b,cap)
    c=profiles((v for u,v in edges),n,b,cap)
    answer=[0]*(cap+1)
    for j in a.keys() & c.keys():
        l=n-j
        budget=n**3-n-2*(l**3-l) if full_only else n**3-l**3-j
        for (u,p),(v,q) in product(a[j],c[j]):
            if 3*n*n*(u+v)>b*b*budget:
                continue
            if v<=u:
                answer[j]+=matching_count(edges,p,q,n,b)
            else:
                answer[j]+=matching_count([(y,x) for x,y in edges],q,p,n,b)
    return answer


def band_queens(n,b=2,allowed=None,full_only=True,symmetry=True):
    """b fixed bands. allowed is a collection of 0-based squares."""
    if not isinstance(n,int) or n<0 or not isinstance(b,int) or b<1:
        raise ValueError("invalid n or b")
    if allowed is not None:
        allowed=set(allowed)
        if any(not (0<=i<n and 0<=j<n) for i,j in allowed):
            raise ValueError("cell outside board")
        symmetry=False
    row=[1]+[0]*n
    for R,C,mult in axis_pairs(n,symmetry):
        colors=([],[])
        for i in range(n):
            if R>>i&1:
                for j in range(n):
                    if (C>>j&1) and (allowed is None or (i,j) in allowed):
                        colors[(i+j)&1].append((i-j,i+j-(n-1)))
        a,d=[band_matchings(e,n,b,full_only) for e in colors]
        r,c=R.bit_count(),C.bit_count()
        for k in range(n if full_only else max(r,c),n+1):
            t=sum(a[i]*d[k-i] for i in range(max(0,k+1-len(d)),min(k+1,len(a))))
            row[k]+=mult*multiplicity(n,r,k)*multiplicity(n,c,k)*t
    return row[n] if full_only else tuple(row)


if __name__=="__main__":
    import sys
    for a in sys.argv[1:] or ["4"]:
        n=int(a)
        print(n,band_queens(n,b=2))
