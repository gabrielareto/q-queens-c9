"""Leading-cycle calculation. Run with python3 -B solve.py 9 4."""
import sys
from multiprocessing import Pool
from kernels import raw, Events, compose, inner, zero, factorial
# Entries give (row, column, kernel name, scalar). The odd block is
# similar to a symmetric block, with factors 2 and 1 instead of sqrt(2).
# The extra all-diagonal parity channel supplies one +D and one -D.
# Each tuple starts with (name, multiplicity). See the note for the basis.
SECTORS=[
    ('symmetric',1,[(0,0,'A',1),(0,1,'P',2),(1,0,'Q',2),(1,1,'D',1)]),
    ('odd',2,[(0,1,'S',2),(1,0,'T',1)]),
    ('axis',1,[(0,0,'A',-1)]),
    ('minusD',2,[(0,0,'D',-1)]),
    ('plusD',1,[(0,0,'D',1)])]
TR=dict(A='A',D='D',P='Q',Q='P',S='T',T='S')

def sector(args):
    (name,weight,entries),B,N=args
    I=sorted({i for i,j,r,c in entries})
    G=[{}]
    total=[zero]*(N+1)
    pairs=[zero]*(N+1)
    for h in range(1,N):
        # G_h = K_h + sum G_i K_{h-i}. Transpose the right factor for compose.
        E={(a,b):Events() for a in I for b in I}
        for u,v,r,c in entries:
            E[u,v].extend(B[h][r],c)
            for i in range(1,h):
                for a in I:
                    compose(E[a,v],G[i][a,u],B[h-i][TR[r]],c)
        G.append({a:v.jumps() for a,v in E.items()})
        for j in range(1,N-h+1):
            for u,v,r,c in entries:
                total[j+h]+=j*c*inner(G[h][v,u],B[j][TR[r]])
                for a,b,s,d in entries:
                    if (a,b)==(v,u):
                        pairs[j+h]+=j*c*d*inner(B[h][s],B[j][TR[r]])
    return (name,weight,total,pairs)

def solve(N=9,workers=1):
    if not __debug__ or N<2 or workers<1:
        raise ValueError("Use assertions, N >= 2 and a positive worker count")
    B=raw(N-1)
    todo=[(x,B,N) for x in SECTORS]
    if workers<2: parts=list(map(sector,todo))
    else:
        with Pool(workers) as pool: parts=pool.map(sector,todo)
    answer=[]
    print('k  c(k,1)  contribution_m=2  contribution_m>=3')
    # For tr(K^m)/(2m), mark one edge by differentiating with respect
    # to the formal variable. Subtract tr(K^2)/8 to halve length two.
    for k in range(2,N+1):
        a=sum(w*t[k] for _,w,t,p in parts)
        b=sum(w*p[k] for _,w,t,p in parts)
        s=(-1)**k*factorial(k-1)
        z=s*(2*a-b)/4
        print(k,z,s*b/4,s*(a-b)/2)
        answer.append(z)
    return answer
if __name__=='__main__':
    solve(*map(int,sys.argv[1:]))
