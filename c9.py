"""Leading connected coefficient c_{9,0} in Bill Parker's normalization.
No downloads, input files, floating point or third-party packages.
Run python3 c9.py. See the accompanying check note for the argument.
"""
from fractions import Fraction as Q
from math import comb, factorial

def product(f,g,r):
    return sum(f[j]*g[r-j] for j in range(r+1))

def tree_totals(n):
    # At (i,j) the four line factors are 1+t times the line sum of H
    # in the sense 1 + t*(line sum). Every line includes this cell.
    lines = [[[1] for _ in range(m)] for m in (n,n,2*n-1,2*n-1)]
    cells = []
    for i in range(n):
        for j in range(n):
            ids = (i,j,i+j,n-1+i-j)
            factors = [lines[d][ids[d]] for d in range(4)]
            cells.append((ids,*factors,[],[]))
    result = [0]
    for r in range(9):
        for family in lines:
            for a in family:
                a.append(0)
        for ids,a,b,c,d,p,q in cells:
            # At stage r, the evolving final entry (degree r+1) is never read.
            p.append(product(a,b,r))
            q.append(product(c,d,r))
            f = product(p,q,r)
            for family,index in zip(lines,ids):
                family[index][-1] += f
        sums = [sum(a[-1] for a in family) for family in lines]
        if len(set(sums)) != 1:
            raise ArithmeticError('Four line totals disagree')
        result.append(sums[0])
    return result

def leading(start=1,verbose=False):
    # 2^floor((s-1)/2) divides 16 for 1 <= s <= 9.
    step = 16
    values = [tree_totals(start+step*j) for j in range(11)]
    if verbose:
        print('n T_9(n)')
        for j,v in enumerate(values):
            print(start+step*j,v[9])
    ans = [None]
    for s in range(1,10):
        delta = sum((-1)**(s+1-j)*comb(s+1,j)*values[j][s] for j in range(s+2))
        ans.append(Q((-1)**(s-1)*delta, s*(s+1)*step**(s+1)))
    return ans

if __name__ == '__main__':
    c = leading(verbose=True)
    # Table 2 and C_1 = n^2 in Parker, 10 December 2026.
    reference = [None,1,Q(-10,3),Q(61,2),Q(-2424,5),Q(33553,3),-340864,
                 Q(51842363,4),Q(-5325813865,9)]
    if c[:9] != reference:
        raise ArithmeticError('Mismatch against the known leading coefficients')
    print('C_1 through C_8 match.')
    print('c_9,0 =',c[9])
    print('Increment to theta_8,9 =',c[9]/factorial(9))
