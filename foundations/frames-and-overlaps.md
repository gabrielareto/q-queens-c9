# Frames, shadow overlaps and connected counts

On a $4\times4$ board place a queen at $(1,1)$. A second queen at $(2,4)$ leaves two legal choices for a third queen. Moving the second queen to $(3,4)$ leaves just one. In either case both queens are on the boundary and each forbids ten cells. The change comes from the intersection of the two forbidden sets, which shrinks from six cells to five.

The formulas below count these intersections over all legal placements. They also express the same counts as coefficients of a formal power series. The [exact checks](#exact-checks) reproduce the examples and compare the two calculations.

## Closed shadows and frames

Let $B=\{1,\ldots,n\}^2$ for $n\ge1$ and $N=n^2$. The **closed shadow** $S(x)$ consists of every cell sharing a row, column or diagonal with $x$, including $x$ itself. Write $A(x,y)=\mathbf{1}_{y\in S(x)}$. Thus $A$ is symmetric and $A(x,x)=1$. For a set $U$ put $S(U)=\bigcup_{x\in U}S(x)$.

Let $\mathcal I_q$ contain the sets of $q$ pairwise compatible cells, with $a_q=a_q(n)=|\mathcal I_q|$. The queens are indistinguishable and different sets count separately, even if related by symmetry. We have $a_0=1$ and $a_q=0$ for $q>n$. In the **compatibility graph** two different cells are adjacent when neither lies in the other's shadow. Legal sets are exactly its cliques.

A frame at depth $d$ is the boundary of the remaining square after stripping $d$ outer boundaries. Its side length is $h=n-2d$. Taking $0\le d\le\lfloor n/2\rfloor$ includes a final empty frame for even $n$. Write

$$
w(h)=\begin{cases}
4(h-1)& h\ge2,\\
1&h=1,\\
0&h=0.
\end{cases}
\qquad
b(x)=|S(x)|=3n-2+2d
$$

for $x=(i,j)$ at depth $d=\min(i-1,n-i,j-1,n-j)$. Indeed, the row and column supply $2n-1$ cells. The diagonals add $2n-2-|i-j|-|i+j-n-1|=n-1+2d$ others. Summing by frames gives

$$
M_r=\sum_{x\in B}b(x)^r
=\sum_{d=0}^{\lfloor n/2\rfloor}w(n-2d)(3n-2+2d)^r,
\qquad D=M_1=\frac{10n^3-9n^2+2n}{3}.
$$

One can also obtain $D$ by summing the squares of all line lengths. Rows and columns contribute $2n^3$, diagonals contribute $2n^2+4\sum_{j=1}^{n-1}j^2$, and the $N$ equal-cell pairs each need a correction of $-3$. Hence $2a_2=N^2-D$ and $a_2=\binom n3(3n-1)$.

For $q$ independent uniform cell choices **with replacement**, the success probability is $q!a_q/N^q$. Each valid set has $q!$ orders. A repeated cell fails the test. Before conditioning, the expected number of cells left free by $m$ choices is $\sum_x(1-b(x)/N)^m$, by independence for each fixed target $x$. Conditioning all $m$ choices to be compatible gives a different average in general.

## Extension by one queen

For $P\in\mathcal I_m$ let $d_P(z)=|P\cap S(z)|$. An occupied cell has coverage one. Each empty cell has at most one covering queen on each of its four lines. Consequently $0\le d_P(z)\le4$ for every $m$. Define the moments

$$
B_{m,j}=\sum_{P\in\mathcal I_m}\sum_{z\in B}\binom{d_P(z)}j,
\qquad 0\le j\le4.
$$

Expanding $t^{d_P(z)}=(1+(t-1))^{d_P(z)}$ gives the full distribution of coverage over all pairs $(P,z)$,

$$
\sum_{P\in\mathcal I_m}\sum_{z\in B} t^{d_P(z)}
=\sum_{j=0}^4 B_{m,j}(t-1)^j.
$$

The constant term counts exactly the possible extensions. Every set of $m+1$ queens has $m+1$ choices of the last queen. Thus

$$
(m+1)a_{m+1}=\sum_{j=0}^4(-1)^j B_{m,j},\qquad B_{m,0}=Na_m.
$$

The conditional average number of free cells is $(m+1)a_{m+1}/a_m$ when $a_m>0$. Divide by $N$ for the next uniform draw's conditional success probability.

### Computing the moments by cliques

Write $q_r(R)$ for the number of compatible $r$-sets in $R\subseteq B$, with $q_0(R)=1$. For $U\ne\varnothing$ put $I(U)=|\bigcap_{x\in U}S(x)|$, and set $I(\varnothing)=N$. Mark the $j$ covering queens first, then choose the remaining queens outside their combined shadow. This gives

$$
B_{m,j}=\sum_{U\in\mathcal I_j} I(U)\,q_{m-j}(B\setminus S(U))
\qquad (0\le j\le m).
$$

For $j>m$ the moment vanishes. For $j=m$ one can count the marked cell first, obtaining $B_{m,m}=\sum_z q_m(S(z))$ for $m\le4$. The four-line bound caps the number of marked queens. The completion factor still depends on the geometry of the marked set.

Two useful evaluations are $q_1(R)=|R|$ and

$$
q_2(R)=\binom{|R|}2-\sum_{\ell}\binom{|R\cap\ell|}2.
$$

Here $\ell$ ranges over every row, column and diagonal in both directions. Each incompatible pair of distinct cells lies on exactly one such line.

## Three queens

For a compatible pair $\{x,y\}$ write $I_{xy}=I(\{x,y\})$ and $L_{xy}=N-b(x)-b(y)+I_{xy}$. Counting completions of the pair or choosing the last cell first gives

$$
3a_3=\sum_{\{x,y\}\in\mathcal I_2}L_{xy}
=\sum_{x\in B} q_2(B\setminus S(x)).
$$

On the eight-by-eight board the moment calculation gives $3a_3=82432-60960+9488=30960$, hence $a_3=10320$.

An independent calculation works on ordered triples **allowing repeated cells**. Let $T$ count triples in which all three pairs are incompatible. Inclusion and exclusion on the three pairs gives

$$
6a_3=N^3-3ND+3M_2-T.
$$

Each single required conflict leaves the third cell free. Two required conflicts share a cell $x$ and allow $b(x)^2$ choices for the other two. The last term has the following explicit decomposition.

| Cells of the ordered triple | Contribution to $T$ |
| --- | ---: |
| All equal | $N$ |
| Exactly two distinct | $3(D-N)$ |
| Three distinct on one line | $6(2n+2)\binom n3+24\binom n4$ |
| Triangle with horizontal and vertical legs | $24\sum_{j=1}^{n-1}(n-j)^2$ |
| Triangle with diagonal legs | $24\sum_{j=1}^{\lfloor(n-1)/2\rfloor}(n-j)(n-2j)$ |

With two distinct cells there are three choices of the singleton label. The line count uses $2n+2$ lines of length $n$ and four diagonals of each shorter length. In a noncollinear triple the three sides use three distinct directions among the four available. Two directions are perpendicular and the third makes the triangle isosceles. Its bounding box has spans $j,j$ or $j,2j$ in either order. The first case has four possible right-angle corners. The second has two choices of long axis and two sides for the right angle. In each case six label orders supply the remaining factor. For $n=8$, $M_2=36320$ and $T=17344$.

To evaluate the two parity cases, put $u=\lfloor(n-1)/2\rfloor$. The last sum before its factor of $24$ is $u n^2-3n u(u+1)/2+u(u+1)(2u+1)/3$. Using $w(h)=4(h-1)$ for the frames with $h\ge2$ and adding the center separately for odd $n$ gives

$$
24a_3=4n^6-40n^5+158n^4-300n^3+264n^2-86n+3+(-1)^n(6n-3).
$$

## Four queens

Set $H_x=q_2(B\setminus S(x))$. It counts legal triples containing $x$. The clique formula gives

$$
4a_4=Na_3-\sum_x b(x)H_x
+\sum_{\{x,y\}\in\mathcal I_2} I_{xy}L_{xy}
-\sum_z q_3(S(z)).
$$

For $n=8$ this is $660480-730656+228408-19960=138272$, so $a_4=34568$.

To see the need for the final term, fix $(1,1),(2,3)$ on a five-by-five board. Place the third queen at $(5,2)$ or $(5,4)$. Both triples have shadow sizes $(13,15,13)$ and pair intersections $(7,5,8)$ in order $12,13,23$. Their triple intersections have sizes three and two. The respective numbers of extensions are $25-41+20-3=1$ and $25-41+20-2=2$.

## Five queens

For $U\in\mathcal I_j$ put $R_U=B\setminus S(U)$. Now the extension identity reads

$$
\begin{aligned}
5a_5={}&Na_4-\sum_x b(x)q_3(R_{\{x\}})
+\sum_{U\in\mathcal I_2} I(U)q_2(R_U)\\
&-\sum_{U\in\mathcal I_3} I(U)|R_U|
+\sum_z q_4(S(z)).
\end{aligned}
$$

For $n=8$ this gives $2212352-3257392+1534752-266736+10704=233680$, hence $a_5=46736$.

For an example on a seven-by-seven board, take $(1,1),(7,2),(6,4),(2,5)$ in that order. Move only queen 2 to $(7,6)$. Both sets are compatible. Reading subsets in lexicographic order, the single, double and triple intersection sizes stay equal to $(19,19,21,21)$, $(5,6,7,8,7,7)$ and $(1,2,3,2)$. The fourfold intersection drops from one to zero. There are $49-80+40-8+1=2$ extensions before the move and one after it.

## Layers and the logarithm

For any region $R$ define $Z_R(z)=\sum_{r\ge0}q_r(R)z^r$ and put $Z=Z_B=\sum_{q\ge0}a_qz^q$. All series operations below are formal.

A **layer** is a nonempty compatible set. Count lists $(U_1,\ldots,U_h)$ with $|U_1|=1$ and $U_{i+1}\subseteq S(U_i)$. A cell may recur in different layers. There are no further conditions between layers. Let $L_\alpha$ count lists with ordered sizes $\alpha=(1,r_2,\ldots,r_h)$ and let $P_s$ sum $L_\alpha$ over all such compositions of total size $s$. In particular $P_1=N$ and $P_2=D$.

**Cancellation identity.** For $T\subseteq B$,

$$
Z_{B\setminus T}(z)=
\sum_{\substack{U\subseteq T\\U\ \mathrm{compatible}}}
(-z)^{|U|} Z_{B\setminus S(U)}(z).
$$

Indeed each compatible set $P$ has weight $z^{|P|}\sum_{U\subseteq P\cap T}(-1)^{|U|}$. This vanishes exactly when $P$ meets $T$. Closed shadows ensure disjointness between $U$ and its completion. Divide by $Z$, whose constant term is one. The empty choice terminates the expansion. Every nonempty choice adds a layer and leaves the same quotient with $T$ replaced by $S(U)$. Each step increases the degree, so only finitely many steps contribute to a given coefficient.

Marking one queen gives $Z'(z)=\sum_x Z_{B\setminus S(x)}(z)$. The marked queen starts the list, hence

$$
\frac{Z'(z)}{Z(z)}=\sum_{s\ge1}(-1)^{s-1}P_s z^{s-1},
\qquad
Z(z)=\exp\left(\sum_{s\ge1}(-1)^{s-1}P_s\frac{z^s}{s}\right).
$$

For example, coefficient extraction gives

$$
\begin{aligned}
120a_5={}&P_1^5-10P_1^3P_2+15P_1P_2^2+20P_1^2P_3\\
&-20P_2P_3-30P_1P_4+24P_5.
\end{aligned}
$$

### Recovering the marked moments

Let $H_{s,j}$ sum the lists of total size $s$ whose second layer has size $j$. For $1\le j\le4$,

$$
B_{m,j}=\sum_{s=j+1}^{m+1}(-1)^{s-1-j} H_{s,j}\,a_{m+1-s}.
$$

To prove this, choose a marked cell as the first layer and its $j$ selected covering queens $U$ as the second. Remaining queens contribute $Z_{B\setminus S(U)}$. Divide by $Z$ and expand by the cancellation identity. Exactly $s-1-j$ queens in the subsequent layers carry a minus sign. Multiplying back by $Z$ and extracting degree $m$ with the $j$ selected queens included proves the formula. Thus $B_{4,3}=N L_{13}-L_{131}$ and $B_{4,4}=L_{14}$, using strings to denote the ordered layer sizes.

### Layer sums through five

Write $b_x=b(x)$, $W(R)=\sum_{x\in R}b_x$, $U_x=W(S(x))$, $D_x=q_2(S(x))$, $E_x=q_3(S(x))$, $T_{xy}=S(x)\cap S(y)$ and $V_{xy}=S(x)\cup S(y)$. A sum over $xy$ runs over unordered compatible pairs. The first nontrivial layer sums are

$$
\begin{aligned}
P_3&=\sum_x(b_x^2+D_x),\\
P_4&=\sum_x(b_xU_x+b_xD_x+E_x)+\sum_{xy} I_{xy}|V_{xy}|.
\end{aligned}
$$

The terms correspond in order to $111,12$ and $1111,112,13,121$. The following table gives all eight terms for $P_5$. To derive each row, fix the indicated layer. Earlier and later choices then multiply. For instance, fixing the middle pair in $122$ gives $I_{xy}$ possible first cells and $q_2(V_{xy})$ possible last pairs. For $11111$ each side of the middle cell contributes $U_x$ by symmetry of attack.

| Sizes | Layer held fixed | Count | $n=8$ |
| --- | --- | --- | ---: |
| 11111 | Third | $\sum_x U_x^2$ | 20797952 |
| 1112 | Third | $\sum_x U_x D_x$ | 5473056 |
| 1121 | Third | $\sum_{xy} W(T_{xy})\,q_1(V_{xy})$ | 9124656 |
| 113 | Second | $\sum_x b_x E_x$ | 485248 |
| 1211 | Second | $\sum_{xy} I_{xy} W(V_{xy})$ | 9043184 |
| 122 | Second | $\sum_{xy} I_{xy} q_2(V_{xy})$ | 4515760 |
| 131 | Second | $\sum_{U\in\mathcal I_3}I(U)q_1(S(U))$ | 1010704 |
| 14 | First | $\sum_x q_4(S(x))$ | 10704 |

At $n=8$, $(P_1,P_2,P_3,P_4,P_5)=(64,1520,45808,1496160,50461264)$.

## Labelled connected coefficients

Use [Bill Parker's labelled normalization](https://github.com/Mind37/q-queens-coefficients/blob/7c585e29687776c4cd91ab73c224f81be3308dd4/paper/gamma-paper.pdf) (2026, §2)

$$
C_s=s![z^s]\log Z(z)=(-1)^{s-1}(s-1)!\,P_s,\qquad
P_s=\frac{(-1)^{s-1}}{(s-1)!}C_s.
$$

To see the connected interpretation directly, expand

$$
q!a_q=\sum_{(x_1,\ldots,x_q)\in B^q}
\prod_{i<j}\bigl(1-A(x_i,x_j)\bigr).
$$

Selecting the negative factors specifies a simple graph $G$ on the $q$ labels. Its sign is $(-1)^{|E(G)|}$, and its weight counts assignments satisfying every required conflict. Pairs without an edge are unrestricted. Repeated cells are allowed in these weights. The weight factors over connected components. Grouping by the partition of the labels into components gives the exponential series for $Z$. Indeed the term for $h$ components divides by $h!$ to forget their order, and the factorials of the component sizes account for distributing labels. Taking the logarithm leaves precisely the connected graphs. For three labels the three paths and one triangle give $C_3=3M_2-T=2P_3$.

For the general hard-core gas formulation see A. D. Scott and A. D. Sokal, [*The repulsive lattice gas, the independent-set polynomial, and the Lovász local lemma*](https://arxiv.org/pdf/cond-mat/0309352#page=10), Journal of Statistical Physics 118 (2005), §2.2. The [connected coefficient derivation](../docs/connected-coefficients.md) uses four partitions to track equality in each separate direction.

## The Omega transform

Remove the components of sizes one and two in this labelled expansion. Their exponential factor is $\exp(Nz-Dz^2/2)$ because $C_1=N$ and $C_2=-D$. For any cutoff $k\ge0$, let $\Omega_{n,k}$ retain the remaining series through degree $k$. Then

$$
\Omega_{n,k}(z)\equiv e^{-Nz+Dz^2/2}Z(z)\pmod{z^{k+1}},
\qquad
a_k=[z^k]e^{Nz-Dz^2/2}\Omega_{n,k}(z).
$$

For $3\le s\le k$ this gives $P_s=(-1)^{s-1}s[z^s]\log\Omega_{n,k}$. If $\omega_s=[z^s]\Omega_{n,k}$, then $\omega_1=\omega_2=0$. Consequently the first product correction occurs at degree six,

$$
P_3=3\omega_3,\quad P_4=-4\omega_4,\quad P_5=5\omega_5,\quad
P_6=-6\left(\omega_6-\frac{\omega_3^2}{2}\right)
\quad(k\ge6).
$$

### Direct calculation by degrees

There is a direct formula with no prior $a_q$ values. For a polynomial in $u_1,\ldots,u_m$, let $\mathcal F$ sum the coefficients of monomials with every exponent at least two. Apply this degree by degree in $z$, with the empty product contributing one. Then, modulo $z^{k+1}$,

$$
\Omega_{n,k}(z)\equiv
\sum_{m=0}^k\frac{z^m}{m!}\sum_{X\in B^m}
\mathcal F\left[
\prod_{i=1}^m e^{-zu_i b(x_i)}
\prod_{i<j}(1-u_i u_j A(x_i,x_j))
\right].
$$

In any remaining graph, mark its $m$ vertices of degree at least two **before** deleting any leaves. Every other vertex is a leaf adjacent to one marked vertex. A marked vertex at $x_i$ with $\ell$ leaves contributes $(-zu_i b(x_i))^\ell/\ell!$ since leaf choices may coincide. The second product handles edges between marked vertices. Every exponent counts its original degree. The filter enforces the unique choice of marked vertices. The denominator $m!\prod_i\ell_i!$ is the labelled-series factor for choosing these vertices and assigning the leaves to them. This proves the formula.

### What the product still enumerates

The frame sum eliminates many separate leaf choices. The term $m=k$ has no leaves and the filter retains every labelled graph of minimum degree at least two, including disconnected graphs. For $k\ge3$, fixing one spanning cycle already leaves $2^{\binom k2-k}$ choices of additional edges.

One can also encode $X$ by a Laurent monomial with independent variables for every pair. Write $x_i=(r_i,c_i)$ and use

$$
\prod_{i<j} U_{ij}^{r_i-r_j}V_{ij}^{c_i-c_j}.
$$

If $J(v)=\sum_{t=1-n}^{n-1}v^t$, the coefficient of the opposite displacement in $J(U)J(V)$ is one. In $J(U)+J(V)+J(UV)+J(U/V)-3$ it is the attack indicator, with a single copy of the origin. Taking the constant term against these pair factors implements the two alternatives of each edge factor.

Even before the pair factors, summing the displayed monomials over $B^k$ for $k\ge1$ gives exactly $(n^k-(n-1)^k)^2$ distinct monomials. Equal differences identify assignments up to common translation. Normalize the minimum in each coordinate to zero. Each coordinate then has $n^k-(n-1)^k$ possible vectors. If their maxima are $a,b$, the multiplicity is $(n-a)(n-b)$. These counts describe the indicated expansions. They give no lower bound for other evaluation orders or for the counting problem itself.

## Exact checks

Run the following command from the directory containing the script with Python 3.10 or later. It uses only the standard library.

~~~sh
python3 check_frames.py
~~~

The script enumerates legal sets by increasing row. For $1\le n\le8$ it checks the frame sizes, both triple counts, layer sums against the logarithm through degree five, and the marked moments for $0\le m\le4$ against direct coverage. It also checks the three moves above, counts all sixteen layer types directly for $n\le5$, evaluates the degree filter through degree six for $n\le3$, and checks one-coordinate displacement multiplicities for $n\le6$ and $k\le5$. These finite tests complement the counting arguments.
