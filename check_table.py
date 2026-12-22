"""Optional check using a local copy of Bill Parker's q-queens-coefficients.
Run python3 check_table.py /path/to/q-queens-coefficients
Only the project's GF files and its Python modules are needed. Read-only.
"""
import sys
from pathlib import Path
from math import factorial
from fractions import Fraction as Q
from c9 import leading

def div_exact(f,g):
    # Polynomial division in ascending order, with g[-1] = 1 or -1.
    if len(f)<len(g):
        return None
    h=list(f)
    out=[0]*(len(f)-len(g)+1)
    for i in reversed(range(len(out))):
        out[i]=c=h[i+len(g)-1]*g[-1]
        if c:
            for j,d in enumerate(g):
                h[i+j]-=c*d
    return None if any(h) else out

def check_poles(D,q):
    # Make sure no primitive root omitted in top_coeffs can affect gamma_8.
    # This check is for these finitely many files only.
    phi={}
    for m in range(1,22):
        f=[1]+[0]*(m-1)+[-1]
        for j in range(1,m):
            if m%j==0:
                f=div_exact(f,phi[j])
        phi[m]=f
        e=0
        while (v:=div_exact(D,f)) is not None:
            e+=1
            D=v
        if 6%m and e>max(0,2*q-8):
            raise ValueError(f'Additional pole, q={q}, order of root {m}')
    if D != [1]:
        raise ValueError('Unaccounted denominator factor')

def expansion(A,C9,mul):
    # Truncate all x-polynomials after x^8. A_j(x) contains gamma_i(j;n).
    # B_s = s*[y^s] log A. Use A' = A (log A)'.
    B={}
    for s in range(1,9):
        v=[s*t for t in A[s]]
        for j in range(1,s):
            v=[a-b for a,b in zip(v,mul(B[j],A[s-j])[:9])]
        if any(v[:s-1]):
            raise ValueError(f'Unexpected terms in C_{s}')
        B[s]=v
    B[9]=[0]*8+[C9/factorial(8)]
    # U = exp(log A - y). Then m U_m = sum_{s>=2} B_s U_{m-s}.
    U=[[Q(1)]+[Q(0)]*8]
    for m in range(1,17):
        v=[Q(0)]*9
        for s in range(2,min(m,9)+1):
            v=[a+b for a,b in zip(v,mul(B[s],U[m-s])[:9])]
        U.append([a/m for a in v])
    return B,U

def check(path):
    sys.dont_write_bytecode=True
    if not (path/'check_against_gf.py').is_file():
        raise SystemExit('Pass the root directory of the q-queens-coefficients repository.')
    sys.path.insert(0,str(path.resolve()))
    from check_against_gf import load_gf,top_coeffs
    from gamma_from_connected import polymul
    lines=Path(__file__).with_name('theta8.tsv').read_text().splitlines()[1:]
    table={int(i):tuple(map(Q,data)) for i,*data in map(str.split,lines)}
    if sorted(table)!=list(range(4,17)):
        raise ValueError('Wrong table index set')
    gf={}
    for q in range(2,9):
        p,d=load_gf(q)
        check_poles(d,q)
        gf[q]=top_coeffs(p,d,q,8)
    c=leading()
    for r in range(6):
        A={0:[Q(1)]+[Q(0)]*8,1:[Q(1)]+[Q(0)]*8}
        A.update({q:gf[q][r] for q in gf})
        B,U=expansion(A,c[9],polymul)
        for q in range(1,9):
            if B[q][q-1]*factorial(q-1)!=c[q]:
                raise ValueError(f'Leading term mismatch at q={q}')
        for m in range(17):
            a,b,h,d=table.get(m,(0,0,0,0))
            expected=a+b*(-1)**r+h*(r%3==0)+d*(0,1,-1)[r%3]
            if U[m][8]!=expected:
                raise ValueError(f'Mismatch at residue {r}, m={m}')
        print(f'n mod 6 = {r}, gamma_8(9;n) =',
              sum(U[m][8]/factorial(9-m) for m in range(10)))
    print('OK: 13 nontrivial rows x 6 residues, plus zero rows m=0..3.')

if __name__=='__main__':
    if len(sys.argv)!=2 or not __debug__:
        raise SystemExit('Run python3 check_table.py /path/to/q-queens-coefficients without -O')
    check(Path(sys.argv[1]))
