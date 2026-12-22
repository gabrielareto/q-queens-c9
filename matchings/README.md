# Exact counts by diagonal matchings

This branch of the investigation computes the **whole** count $a_q(n)$, including $q=n$. It also works on a set $H$ of allowed cells. A hole forbids occupancy and leaves lines of attack intact. Distinct symmetric images count separately. The formulas use finite sums. Their straightforward evaluations are exponential.

The [connected-coefficient calculation](../docs/connected-coefficients.md) uses none of the time bounds in this note. This derivation and the programs were produced with ChatGPT. They are provided for review, with no assertion of historical priority, a practical speed advantage or an independently certified complexity improvement.

## 1. Occupancy from sampling with replacement

For $0\le b\le r\le m$ set $W_{m,r}(b)=(-1)^{r-b}\binom{m-b}{r-b}$ and set it to zero elsewhere. For any $X\subseteq D$ with $|D|=m$,

$$
\sum_{X\subseteq Y\subseteq D}W_{m,r}(|Y|)=\mathbf1_{\{|X|=r\}}.
$$

Sum first over every $r$-set $T$ containing $X$, then over $X\subseteq Y\subseteq T$ with sign $(-1)^{r-|Y|}$. Only $T=X$ survives.

Let $n\ge1$ and let $\mathcal L$ comprise the $6n-2$ rows, columns and individual diagonals, including singletons. Each cell has four distinct line labels. Let $a_H(Y)$ count allowed cells whose four labels belong to $Y$. Counting labelled tuples with replacement yields

$$
q!\,Q_H(q,n)=\sum_{Y\subseteq\mathcal L} W_{6n-2,4q}(|Y|)\,a_H(Y)^q.
$$

Here $Q_H$ counts legal sets. Use $0^0=1$. The support test requires exactly $4q$ distinct lines. Coincident cells and all other violations have smaller support. With $H$ the full board the probability of success is $q!a_q(n)/n^{2q}$. For four queens on a four-by-four board it is $48/16^4=3/4096$. Evaluating all line masks visits $2^{6n-2}$ subsets.

## 2. Two smaller graphs

Use row and column coordinates $r,c=0,\ldots,n-1$. Select masks $R,C$ of rows and columns. For each of the two colours $(r+c)\bmod 2$, represent an allowed cell in $R\times C$ by an edge between the diagonal labels

$$
d=r-c,\qquad s=r+c-(n-1).
$$

Each side of the bipartite graph has at most $n$ offsets, since their parity is fixed within that side and colour. A set of cells avoids diagonal attacks exactly when its edges form a matching in each graph. For a graph with sides $U,V$, let $m=|V|$ and $d_u(Y)=|N(u)\cap Y|$. Its number of $j$-matchings is

$$
B(j)=\sum_{Y\subseteq V}W_{m,j}(|Y|)[z^j]\prod_{u\in U}(1+d_u(Y)z).
$$

The product selects at most one edge at each $u$. The support test enforces distinct right endpoints. With $B_0,B_1$ evaluated for each mask pair, a second application to the occupied rows and columns gives

$$
Q_H(q,n)=\sum_{R,C}W_{n,q}(|R|)W_{n,q}(|C|)
\sum_{j=0}^q B_0(j;R,C)B_1(q-j;R,C).
$$

For $q=n$ the outer weight is $(-1)^{|R|+|C|}$. In [queens_exact.py](queens_exact.py) a sufficiently large integer base separates all polynomial coefficients without carries. Their sum is bounded by $(m+1)^{|U|}$. For each of $4^n$ mask pairs the two matching arrays are evaluated separately, then convolved. This gives $O^*(8^n)$ time with polynomial space, where the star suppresses polynomial factors. It is a nonrecursive finite expression for all $q$. The number of subsets remains large.

## 3. An alternative sign filter

For a degree-$j$ homogeneous polynomial $P$ in $m$ variables, take $0\le j\le m$ and $r=\lfloor j/2\rfloor$. On a monomial let $w$ count its odd exponents. The possible values are $j,j-2,\ldots,j-2r$. The monomial is squarefree precisely when $w=j$. Its indicator on these values is

$$
p_j(w)=\prod_{t=1}^r\frac{w-j+2t}{2t}.
$$

Let $\sigma_Y$ assign sign $-1$ on $Y\subseteq V$ and $+1$ elsewhere. Put

$$
K_b(a)=\sum_t(-1)^t\binom at\binom{m-a}{b-t},\qquad
\lambda_i=2^{-m}\sum_{w=0}^m K_w(i)p_j(w).
$$

Only allowable binomial indices contribute. Then the sum of coefficients of the squarefree monomials is

$$
\sum_{i=0}^r\lambda_i\sum_{|Y|=i}P(\sigma_Y).
$$

Indeed if $S$ indexes odd exponents and $x_v=(-1)^{\mathbf1_{v\in S}}$, then $w=(m-\sum_v x_v)/2$. Reducing $p_j(w)$ by $x_v^2=1$ gives a multilinear polynomial of degree at most $r$. Its coefficient on a set $Y$ is the average against $\prod_{v\in Y}x_v$, which equals $\lambda_{|Y|}$ by grouping $S$ by size. This product is exactly the value of the original monomial on $\sigma_Y$.

Apply the filter to $[z^j]\prod_{u\in U}(1+z\sum_{v\in N(u)}X_v)$. Distinct left endpoints come from the product and distinct right endpoints from squarefreeness. For groups of disjoint variables with fixed separate degrees, multiply the filters. [queens_signed.py](queens_signed.py) checks the required weights at every possible $w$. Related sign and differential-operator decompositions are cited below.

## 4. Which profiles can occur?

For $j$ queens of one colour let $E$ be the sum of $d^2+s^2$ and set $l=n-j$. In an actual legal placement,

$$
2(j^3-j)\le3E\le A_h(n,j),\quad
A_1=n^3-l^3-j,\qquad A_2=n^3-n-2(l^3-l).
$$

Use $h=1$ for any $q$ and $h=2$ only for $q=n$. Indeed $b$ numbers with gaps at least $\delta$ have sum of squares at least $\delta^2 b(b^2-1)/12$ by subtracting their mean and summing squared pair differences. Both offset sets for one colour have gaps at least 2, yielding the lower bound. Write $x=r-(n-1)/2,y=c-(n-1)/2$. Then $d^2+s^2=2x^2+2y^2$. Subtract the minimum squares of the $l$ rows and $l$ columns unused by this colour from the full totals, with gaps at least 1, to get $A_1$. For a full placement the sum of both colours' energies is $(n^3-n)/3$. Subtract the lower bound for the other colour to obtain $A_2$.

Thus $j^2+3nj\le3n^2+1$ in general, and $3(2j-n)^2\le n^2+2$ at $q=n$. These inequalities hold after imposing all four directions. Their use inside the outer sum needs care.

Fix $B$ independent of $n$ and bin the original offsets by $g(v)=\lfloor B|v|/n\rfloor$. Put $x_i=i/B$, $T(p)=\sum_i x_i^2p_i$. A matching has two endpoint count profiles $\alpha,\beta$, each of total $j$. Retain only

$$
3n^2(T(\alpha)+T(\beta))\le A_h(n,j).
$$

No legal placement is discarded. For any diagonally legal set the predicate has the same value in every containing rectangle because it uses the original coordinates. Consequently an invalid set either disappears everywhere or still cancels under row and column inversion. Renumbering the cells after applying a mask would invalidate this reasoning.

Orient each retained profile pair once so that $T(\beta)\le T(\alpha)$, keeping the original orientation on ties. In [queens_bands.py](queens_bands.py) the matching polynomial becomes

$$
[y^\alpha z^\beta]\prod_{u\in U}
\left(1+y_{g(u)}\sum_{v\in N(u)}z_{g(v)}X_v\right).
$$

Its degree in band $i$ of the right-side variables is $\beta_i$. For $m_i$ available right-side offsets in that band the number of sign evaluations is bounded by $\prod_i\sum_{a=0}^{\lfloor\beta_i/2\rfloor}\binom{m_i}{a}$.

## 5. The proposed asymptotic bound and its cost

For fixed $B$, $m_i\le n/B+2$ because offsets have spacing two on each side of zero. The orientation gives $T(\beta)\le A_h/(6n^2)$. The tangent of $1-h(1-a)^3$ at $a=3/4$ bounds it above by $1-5h/32+3ha/16$. Substituting $a=j/n$ gives

$$
\sum_i (x_i^2-h/32)\,\frac{\beta_i}2\le
\frac n{12}(1-5h/32)+O(1/n).
$$

Set $r_i=\lfloor\beta_i/2\rfloor$ and $t_i=2^{-3(x_i^2-h/32)}$. The last term of each binomial sum is largest since $r_i\le m_i/2$. Therefore

$$
\sum_{a=0}^{r_i}\binom{m_i}a
\le(n+1)\binom{m_i}{r_i}
\le(n+1)(1+t_i)^{m_i}t_i^{-r_i}.
$$

This also covers $t_i>1$. Rounding down in the weighted sum changes the bound by $O(B)$. Multiplying over bands and including the $4^n$ outer masks gives the proposed $O^*(C_{h,B}^n)$ time bound with

$$
C_{h,B}=4\,2^{(1-5h/32)/4}
\left[\prod_{i=0}^{B-1}(1+2^{-3((i/B)^2-h/32)})\right]^{1/B}.
$$

Profiles and marker tables each have at most $(n+1)^{2B}$ entries. The sign choices can be streamed. Before filtering, the sums of absolute coefficients are bounded by $(n+1)^n$. The denominators of the sign filter divide $2^{m+r}r!$ per group. Multiplying over the groups gives polynomial bit lengths, and the division after a complete profile is exact. This gives polynomial space for fixed $B$. The polynomial factors are enormous at the values below. The base alone gives no practical timing comparison.

[verify_bound.py](verify_bound.py) bounds $(C_{h,B}/c)^B$ from above using rational arithmetic. It uses $L=693148/10^6>\log 2$, verified by the Taylor polynomial of degree 12 at $L$. For $u=-3((i/B)^2-h/32)$, set $y=(u+3)L$. Then $0\le y<3$ and
$2^u\le(\sum_{a=0}^{20}y^a/a!+y^{21}/(21!(1-y/22)))/8$.
The remaining terms are bounded by a geometric series. The program rounds upward in each factor.

| Scope | $h$ | $B$ | $c$ | Upper bound on $(C_{h,B}/c)^B$ |
|---|---:|---:|---:|---:|
| Full placements | 2 | 128 | 37/5 | 0.879958 |
| All sizes | 1 | 128 | 371/50 | 0.916202 |
| All sizes | 1 | 2048 | 37/5 | 0.687499 |

A ratio under one checks the stated constant. It does not certify the combinatorial or complexity argument.

## Checks and precedents

From this directory use Python 3.10+ without optimization.

```sh
python3 queens_exact.py 8
python3 test_exact.py 7
python3 test_geometry.py 7
python3 test_bands.py
python3 verify_bound.py
```

The first command ends in 92. The checks compare all 530 allowed-cell masks for $n=1,2,3$ and 60 seeded masks at sizes 4 and 5 with direct subset enumeration. The banded variants use 536 of these masks. The two large values of $B$ are smoke-tested only on very small boards. Full-board targets come from [the project's row traversal](../records/triangle.cpp).

- Kevin Pratt, [*Closed-Form Expressions for the n-Queens Problem and Related Problems*](https://arxiv.org/pdf/1609.09585#page=4), arXiv:1609.09585v3 (2017), Theorem 3.6. A prior finite formula for the classical case.
- Hwangrae Lee, [*Power Sum Decompositions of Elementary Symmetric Polynomials*](https://arxiv.org/pdf/1508.05235), arXiv:1508.05235v1 (2015), Theorems 2.1 and 4.1. Odd and even degree sign decompositions.
- Kevin Pratt, [*Waring Rank, Parameterized and Exact Algorithms*](https://arxiv.org/pdf/1807.06194#page=3), arXiv:1807.06194v4 (2019), Observation 5. Differential operators and evaluation of homogeneous polynomials.
