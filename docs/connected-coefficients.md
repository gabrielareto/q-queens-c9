# Connected coefficients, from random cells to one cycle

This is a technical companion to the [eight-page note](../gamma9/Queens_gamma9.pdf). It gives the intermediate identities, the finite-board interpretation, and the dependencies behind the numerical tables. The arguments in T and U below are research derivations from this project, developed using ChatGPT and awaiting independent review. The references mark prior results. Section X gives an exact, expensive way to specify every remaining coefficient.

## N. Conventions and a two-queen example

Throughout, $n\ge1$ is the side of an ordinary square board. $a_q(n)$ counts **sets** of $q$ nonattacking squares. A rotation of a set counts separately if it gives a different set. Put $a_0=1$, and $a_q=0$ for $q>n$. Use the four projections $x,y,x+y,x-y$. Line length is measured in lattice steps. A point on a diagonal through itself is included.

Take two uniform independent draws with replacement. For one of the two axes there are $n^3$ ordered pairs on a common line. For one diagonal family, there are $n^2+2\sum_{b=1}^{n-1}b^2=(2n^3+n)/3$. If the two cells are distinct, at most one projection agrees. For the $n^2$ coincident pairs all four agree. The number of incompatible draws and the unlabelled answer are

$$
S=\frac{10n^3-9n^2+2n}{3},\qquad a_2(n)=\frac{n^4-S}{2}.
$$

Let $Z_n(t)=\sum_{q\ge0}a_q(n)t^q$. Use [Parker's normalization](https://github.com/Mind37/q-queens-coefficients/blob/7c585e29687776c4cd91ab73c224f81be3308dd4/paper/gamma-paper.pdf) throughout.

$$
C_k(n)=k![t^k]\log Z_n(t),\qquad
c_{k,j}(n)=[n^{k+1-j}]C_k(n),\qquad
\gamma_i(q;n)=[n^{2q-i}]a_q(n).
$$

Coefficient extraction in $n$ takes place in the polynomial for the relevant residue class with the number of pieces fixed. We omit $n$ for a constant coefficient. The index $i$ is the drop in degree from $2q$. A connected block with indices $(k,j)$ consumes $k-1+j$ units of that drop. The earlier normalization $P_k$ in the [overlap calculation](../foundations/frames-and-overlaps.md) is $(-1)^{k-1}C_k/(k-1)!$.

Here $C_1=n^2$ and $C_2=2a_2-a_1^2=-S$. Thus $c_{2,0}=-10/3$, $c_{2,1}=3$, $c_{2,2}=-2/3$. The $3n^2$ correction comes from repeated draws. The last term comes from the sum of squared diagonal lengths. This small example separates the two phenomena needed at higher orders.

## R. From random draws to rank

A labelled tuple of $k$ iid uniform cells is legal with probability $k!a_k(n)/n^{2k}$. All draws have equal weight, even those with repeated cells. A uniform distribution on multisets would have different weights. Apply partition inversion to each projection. For one direction a block $B$ imposes equality and carries $(-1)^{|B|-1}(|B|-1)!$. Summing over partitions of an actual equality class amounts to summing permutation signs by the cycle decomposition. This vanishes for class size greater than one.

Let $F$ consist of four set partitions on the same labels. Write $w_F$ for the product of their block weights and $E_F(n)$ for the number of labelled assignments satisfying all imposed equalities. Other equalities are allowed. The incidence graph joins each nonsingleton block to all its labels. Different components use disjoint sets of independent draws and have multiplicative weights. The exponential formula gives

$$
k!a_k(n)=\sum_F w_FE_F(n),\qquad
C_k(n)=\sum_{F\ {\rm connected}}w_FE_F(n).
$$

The second identity follows by extracting a formal logarithm. It agrees with the connected expansion of the hard-core partition function in [Scott and Sokal, `2.2, equations (2.7)–(2.11)](https://arxiv.org/pdf/cond-mat/0309352#page=10). The four partitions package equal projections before any geometrically redundant equations are removed.

Replace each block by any spanning tree on its labels, marking each edge with the block direction. Set

$$
e_F=\sum_B(|B|-1),\qquad r_F=\operatorname{rank}_{\mathbb Q}(\text{equality rows}),\qquad
d_F=r_F-(k-1),\qquad D_F=2k-r_F.
$$

In a connected system the incidence cycle rank is $e_F-k+1$. Linear rank can be smaller than the number of equations. For example, four equalities on a pair have rank two.

A spanning tree on the labels leaves two coordinates at its root and one free displacement along each edge. Hence $r_F\ge k-1$. Any remaining edge of colour $d$ has a path in that tree containing a different colour. A path entirely of colour $d$ would close a cycle in a single block tree because distinct blocks of one colour are disjoint. Varying the displacement on the differently coloured edge changes the extra equality. Thus $r_F=k-1$ exactly for incidence trees. Three labels sharing a row are a single block, even though their pairwise conflict graph is triangular.

The solution space has dimension $D_F=k+1-d_F$. Its intersection with the unit cube has full relative dimension since it contains the centre in its relative interior. The integer points after dilation by $n-1$ count the assignments using coordinates $0,\ldots,n-1$. Ehrhart theory gives a quasipolynomial of degree $D_F$ with residue-independent leading coefficient. In the board variable $n$, its degree $D_F-1$ term vanishes by [Chaiken, Hanusa and Zaslavsky, Theorem 4.2, p. 11](https://people.math.binghamton.edu/zaslav/Tpapers/qqs2.pdf#page=11). This vanishing concerns individual subspaces. The full connected sum also contains lower-dimensional subspaces.

## T. Trees and the leading coefficient

For a line $\ell$ and a cell $v$ take formal series with constant terms one,

$$
W_\ell=1+z\sum_{v\in\ell}H_v,\qquad
H_v=\prod_{\ell\ni v}W_\ell,\qquad T_k(n)=\sum_v[z^{k-1}]H_v.
$$

The coefficients are determined one degree at a time. At each line use the whole line, including the parent cell. Root an incidence tree at label 1. Interpret the factorial at a block with $p$ children as all $p!$ orders of its children. Each ordering makes a chain of the same colour. Collapsing maximal monochromatic chains gives the inverse. Each vertex of this ordered representation has four child slots, one in each direction. There are $(k-1)!$ assignments of the remaining labels and the sign is $(-1)^{k-1}$. The rank $k-1$ part of $C_k$ is exactly $(-1)^{k-1}(k-1)!T_k(n)$.

### T1. A probability that can be integrated

The number of possible rooted slot trees is

$$
N_k=\frac{1}{3k+1}\binom{4k}{k}
$$

by Lagrange inversion of $W=z(1+W)^4$. Choose one uniformly. Propose a uniform root and an independent uniform free Cartesian coordinate for each child. The parent's line fixes the other coordinate, which can fall outside the board. All $N_k n^{k+1}$ proposals have the same weight. The survival probability is $T_k(n)/(N_k n^{k+1})$. On the unit square the limiting probability is $|c_{k,0}|/((k-1)!N_k)$. At $k=9$ there are $3\,362\,260$ slot trees and the probability is $1366796867/5868672000$. The line sums integrate over all of them.

### T2. Continuous formula and the midpoint check

Use $S_0=[-1/2,1/2]^2$. For a projection $d$ and its value $s$, set

$$
w_d(s)=1+z\int_{\{v\in S_0:d(v)=s\}}h(v)\,d\lambda_d(v),\qquad
h(v)=\prod_d w_d(d(v)).
$$

Use $dy$ on a vertical line and $dx$ on each other line, including both diagonal families. The diagonal lattice parametrization has one free integer per step. Euclidean arc length would give a spurious factor $\sqrt 2$. Then

$$
c_{k,0}=(-1)^{k-1}(k-1)![z^{k-1}]\int_{S_0}h(v)\,dv .
$$

Indeed, scale $z$ on the finite board by $1/n$ and centre cells at $(i-(n+1)/2)/n$ for $1\le i\le n$. Every line samples the midpoints of intervals of length $1/n$ covering its whole fibre. On diagonals this uses that $n(x+y)$ and $n(x-y)$ are integers. At fixed degree, each limiting profile is continuous and piecewise polynomial with rational data. Slice the products at the knots of earlier profiles. Integration endpoints are affine and change order at rational points. Bounded derivatives on the finitely many pieces give a uniform Lipschitz bound.

Midpoint error is $O_k(n^{-3})$ per smooth interval and $O_k(n^{-2})$ on each of a bounded number of intervals meeting a knot. Products preserve an accumulated $O_k(n^{-2})$ error at fixed degree. Induct on the degree and apply midpoint quadrature in both coordinates. This gives a second proof that the total tree contribution has no term of degree $k$.

### T3. An independent way to evaluate the same tree sum

At a vertex of the cube section for one tree, complete the rank by fixing $k+1$ boundary coordinates. The remaining square matrix has $k-1$ rows. Select a nonzero determinant term. Orient each tree edge towards the endpoint owning its chosen column. The oriented tree is acyclic. In topological order the matrix is block triangular, grouping rows by the chosen endpoint. Each label has as many incoming rows as free coordinates. A one-coordinate block has determinant $\pm1$, and a nonsingular two-coordinate block has determinant $\pm1$ or $\pm2$. There are at most $\lfloor(k-1)/2\rfloor$ double blocks. Cramer's rule gives a sufficient step $D=2^{\lfloor(k-1)/2\rfloor}$.

For any $a\ge1$ the leading coefficient follows by an exact difference on one polynomial constituent,

$$
c_{k,0}=\frac{(-1)^{k-1}}{k(k+1)D^{k+1}}
\sum_{j=0}^{k+1}(-1)^{k+1-j}\binom{k+1}{j}T_k(a+jD).
$$

For $k=9,10$ the step is 16. The [general lattice program](../records/trees.py) and [continuous program](../volumes.py) use different arithmetic. The step argument applies to the tree part alone. It supplies no step bound of 16 for a cycle.

## U. The second coefficient

By R, a rank $k-1$ system has zero coefficient at degree $k$ and ranks above $k$ have lower degree. Hence, with sums restricted to connected systems,

$$
R_k(n)=\sum_{r_F=k}w_FE_F(n),\qquad c_{k,1}=\lim_{n\to\infty} n^{-k}R_k(n).
$$

This proves constancy. The following reduction avoids enumerating all the systems in that sum.

### U1. Why one cycle suffices

Retain a spanning tree and one additional independent equality. Their monochromatic forests give refined partitions, $e_F=k$, the original row space and exactly one incidence cycle. Let $m$ count the labels on this cycle. Consecutive cycle blocks have different colours.

For $m\ge3$ join the two cycle labels inside each cycle block and attach the other labels in trees. In the resulting polygon, the only condition on signed displacements along prescribed directions is closure. Between distinct cycle labels the possible displacement vectors form the intersection of the spans of the two complementary arcs. Every arc with two or more edges spans the plane since its first two directions differ. A single-edge arc forces just its own projection. Every off-cycle edge on a connecting path has an independently variable displacement. A forced equality therefore requires the entire path to lie in its one colour, already a block. There can be no extra projected equality merging two blocks without changing the rank.

For $m=2$, two directions force a pair to coincide. Identify the labels and merge incident blocks that now meet within each colour. The dimension is still $k$, so the rank on $k-1$ labels is $k-2$. This gives an incidence tree. Its free displacements force no additional coincidence, and its forced single-colour equalities recover its blocks. Thus the doubled pair and contracted tree are fixed by the row space.

In a colour with $p$ other members of the contracted block, joining the pair gives weight $(-1)^{p+1}(p+1)!$. Splitting it gives total weight

$$
(-1)^p\sum_{i=0}^p\binom pi i!(p-i)!=(-1)^p(p+1)! .
$$

For $t$ joined colours the number of equations is $k-2+t$, and $t\ge2$ is necessary and sufficient for this same flat. The sum relative to the product of split weights is $6-4+1=3$. Keeping only two joins would give 6. Consequently all $e_F=k$ systems with a two-label cycle receive **half weight**, irrespective of their branches. Accidental equality in a particular assignment is already included in $E_F(n)$.

### U2. A finite trace, including multiplicities

Index the $6n-2$ lines by projection and value. For a branch from a parent along $\ell$, a child contributes $X_\ell=z\sum_{v\in\ell}H_v/W_\ell$. The block factorial cancels the factorial of an unordered set of children, so $W_\ell=\sum_{p\ge0}X_\ell^p$. In a cycle block two labels already belong to the cycle. The remaining factor is $(p+1)!/p!=p+1$, giving $W_\ell^2$. Allocate one copy to each of the two labels. Including the two unused directions now gives $zH_v$ per cycle label.

Let $B_{\ell r}(z)=z\sum_{v\in\ell\cap r}H_v(z)$ if the directions differ, and zero otherwise. Intersections count actual cells only. Repeated geometric line values are allowed in nonadjacent positions. A marked starting block and orientation give $2m$ choices, including four for two labels. The distinct abstract labels distinguish repeated visits. Restore the sign, label factorial and U1 correction to get

$$
R_k(n)=(-1)^k k![z^k]\left(\frac{\operatorname{tr}(B^2)}8+
\sum_{m=3}^k\frac{\operatorname{tr}(B^m)}{2m}\right).
$$

This is a finite-board identity. The [partition audit](../gamma9/audit/finite.py) compares both the flat weights and evaluations on actual boards.

### U3. Diagonal parity in the limit

On $S_0$ the two axis intercepts range over $[-1/2,1/2]$. Use one copy of each with length measure. The diagonal intercepts $u=x+y$ and $v=x-y$ range over $[-1,1]$. Use **two copies of each**, with one parity bit per copy and half length measure. Denote the disjoint union by $\mathcal L$ with measure $\mu$.

At discrete mesh points, $nu=i+j-(n+1)$ and $nv=i-j$. Assign the bit of $nu+n+1$ to the first diagonal and the bit of $nv$ to the second. Matching bits exactly characterize integral intersections, for either parity of $n$. An axis and a diagonal require no further parity test. A bit belongs to a line state and must persist at both adjacent intersections. Multiplying each diagonal adjacency by an independent probability $1/2$ can fail. For example, on a four-step all-diagonal cycle all four bits must agree, with probability $2/16$ rather than $1/16$.

Set $K(s,t)=0$ for the same direction, for a crossing outside the square, or for diagonals with unequal bits. Otherwise let $K(s,t)=z h(p)$ at their intersection $p$, with $h$ from T2. Define

$$
\mathcal T_m(z)=\int_{\mathcal L^m} K(s_1,s_2)\cdots K(s_m,s_1)
\,d\mu(s_1)\cdots d\mu(s_m).
$$

For every fixed $k\ge2$,

$$
\boxed{c_{k,1}=(-1)^k k![z^k]\left(\frac{\mathcal T_2(z)}8+
\sum_{m=3}^k\frac{\mathcal T_m(z)}{2m}\right).}
$$

To see this, replace $z$ by $z/n$ in U2. Coefficient extraction in degree $k$ supplies the normalization $n^{-k}$. In each length-$m$ term there is a factor $n^{-m}$ for the $m$ line sums. The profiles converge uniformly at fixed degree by T2. The two diagonal submeshes have half the density, and intersection boundaries have measure zero. This yields exactly the displayed integral. Only coefficients of $h$ up to degree $k-2$ enter. For $k=1$ the result is separately $c_{1,1}=0$.

For $m=2$, the diagonal-diagonal Jacobian of 2 cancels the parity probability of $1/2$. The ten other ordered choices of distinct directions have Jacobian 1. Hence

$$
\mathcal T_2(z)=12z^2\int_{S_0}h(p)^2\,dp.
$$

This identity gives a [scalar test](../gamma9/audit/pair.py) of the exceptional term without composing cycle kernels. It also recovers $c_{2,1}=3$ immediately.

### U4. Implementation invariants

The [direct integration](../gamma9/direct/walks.py) splits each interval at zero. There are four signed axis states and eight signed diagonal states, counting parity. A walk of length $m$ is divided into two paths of lengths $\lfloor m/2\rfloor$ and $\lceil m/2\rceil$ with common endpoints. The intermediate integrations weight interior states. The two endpoints are weighted once upon closing the walk. Polygon clipping, affine cuts and rational antiderivatives suffice at fixed degree.

The [second integration](../gamma9/kernels/solve.py) decomposes by parity and sign symmetries first. The ordinary four-direction operator has diagonal-to-diagonal weight $1/2$. There is an **extra** operator on the two diagonal directions alone, also with weight $1/2$, for the difference between the two bit states. In each resulting sector $J$, cyclicity of trace gives the differentiated sum

$$
\frac12\operatorname{Tr}\left(((I-J)^{-1}-I)J'\right)
-\frac14\operatorname{Tr}(JJ').
$$

Multiply its coefficient of $z^{k-1}$ by $(-1)^k(k-1)!$ and sum with the multiplicities on page 6 of the note. All terms have at least two kernel factors. The inverse denotes a formal series. Both implementations share U1 and U2.

At $k=9$ the two-label contribution is $-283875454068$ and the remaining lengths sum to $-3283182770869615661/8505000$. The signed [length breakdown](../gamma9/cycles.tsv) includes the factorial. The sum is $-5697543507717955661/8505000$. A missed factor at length two would survive even if every longer integral were correct.

## A. Assembly for any number of queens

Fix a residue and use $x$ for degree loss, $y$ for labels. In the formal logarithm remove singleton blocks by subtracting $y$. For $i\ge0$ define

$$
\theta_{i,m}(n)=[x^i y^m]\exp\left(
\sum_{k\ge2}\sum_{j=0}^{k+1}
\frac{c_{k,j}(n)}{k!}\,x^{k-1+j}y^k\right).
$$

Each nonsingleton costs at least half its size in degree loss. Thus $m\le2i$. As a coefficient of a polynomial in the board variable of nonnegative degree, the expression also vanishes when $2m<i$. Restoring the singleton factor $e^y$ gives [Parker's block formula](https://github.com/Mind37/q-queens-coefficients/blob/7c585e29687776c4cd91ab73c224f81be3308dd4/paper/gamma-paper.pdf), in the notation used here,

$$
\gamma_i(q;n)=\sum_{m=0}^{\min(2i,q)}\frac{\theta_{i,m}(n)}{(q-m)!}.
$$

At loss zero, $\theta_{0,0}=1$. For example, $\gamma_1(q;n)=-5/(3(q-2)!)$ for $q\ge2$. The input $c_{2,0}$ is divided by $2!$ at the block level. The remaining factorial accounts for unused labels.

### A1. Exactly which quantities go beyond the seven input functions

| Input | Value | Effect beyond blocks of sizes 1–8 |
|---|---:|---|
| $c_{9,0}$ | $315730076277/10$ | Add $c_{9,0}/9!$ to $\theta_{8,9}$ |
| $c_{9,1}$ | $-5697543507717955661/8505000$ | Add $c_{9,1}/9!$ to $\theta_{9,9}$ |
| $c_{10,0}$ | $-21218347318726/11$ | Add $c_{10,0}/10!$ to $\theta_{9,10}$ |
| $c_{9,0}$ with $c_{2,0}$ | sizes 9 and 2 | Add $(-5/3)c_{9,0}/9!$ to $\theta_{9,11}$ |

There are seven input generating functions, for $q=2,\ldots,8$, plus $a_0=1$ and $a_1=n^2$. The [assembly notes](../gamma9/assembly/README.md) detail the exact pole extraction. The table above is exhaustive at losses 8 and 9 since a block of size $k$ costs at least $k-1$. If $c_{9,1}$ changes by $\Delta$, the change in $\gamma_9$ is zero for $q<9$ and exactly $\Delta/(9!(q-9)!)$ otherwise. Agreement for $q\le8$ therefore cannot validate that particular coefficient.

The compact [loss-eight table](../theta8.tsv) uses four waves with periods dividing 6. The [loss-nine table](../gamma9/assembly/theta9_compact.tsv) adds a pair of order-four waves and one order-five wave at $m=5$. Both new orders persist for all $q\ge5$ through the factor $1/(q-5)!$. The order-three symmetric term has positive coefficient at $m=5$ and nonnegative coefficients thereafter. The antisymmetric term cannot cancel it. The primitive orders 3, 4 and 5 give least period 60. The [expanded table](../gamma9/assembly/theta9.tsv) supplies the matching upper bound.

### A2. A warning about the classical diagonal

For $q=n=9$, [direct enumeration](../records/placements.tsv) gives $352$. Summing the ten terms $\sum_{i=0}^9\gamma_i(9;9)9^{18-i}$ gives $-11756368437288308540887023/12073600000$. This is an exact **partial sum**. The degree ordering is for fixed $q$. The example rules out interpreting this particular truncation as an accurate count at $q=n=9$. For a finite formula for the entire row see [diagonal matchings](../matchings/README.md).

## X. What would be needed for later coefficients

Write $b_{F,u}(n)=[n^{D_F-u}]E_F(n)$, with values outside the polynomial range taken as zero. For any drop $j$ the exact identity is

$$
c_{k,j}(n)=\sum_{\substack{F\ {\rm connected}\\d_F\le j}}w_F b_{F,j-d_F}(n).
$$

This describes an exhaustive procedure. For rank $r$ the denominators of the vertices of each section divide nonzero $r$-row minors after fixing boundary coordinates. The row norms are at most 2, so the determinants have magnitude at most $2^r$. A sufficient step is $h=\operatorname{lcm}(1,2,\ldots,2^r)$. Pick $a$ in $1,\ldots,h$ congruent to $n$ and interpolate the values $E_F(a+ih)$ for $0\le i\le D_F$ on this one constituent. The bound is usually far too large to be useful. For trees T3 replaces it with a much smaller step.

For $c_{k,2}$ the middle contribution vanishes. Two terms remain,

$$
\sum_{r_F=k+1}w_F b_{F,0}+\sum_{r_F=k-1}w_F b_{F,2},
$$

over connected systems. One must handle dependent constraints from multiple cycles and a lower-order lattice correction to the tree count. The latter is already $-2/3$ at $k=2$, when rank three is impossible. A prescription that just adds one cycle at each step misses this contribution.

At loss ten the inputs beyond sizes 1–8 would include $c_{9,2}$, $c_{10,1}$ and $c_{11,0}$, in addition to products of earlier coefficients. T and U provide formulas for the last two. The first is a different problem. This repository leaves that calculation open.

## References and provenance

- Bill Parker, [*The top eight coefficients of the q-queens counting quasipolynomial, for every q*](https://github.com/Mind37/q-queens-coefficients/blob/7c585e29687776c4cd91ab73c224f81be3308dd4/paper/gamma-paper.pdf), Mind37, 10 December 2026, Theorem 2, Table 2 and `6. [Version 1.0.3](https://doi.org/10.5281/zenodo.25073358).
- Seth Chaiken, Christopher R. H. Hanusa and Thomas Zaslavsky, [*A q-Queens Problem. II. The Square Board*](https://people.math.binghamton.edu/zaslav/Tpapers/qqs2.pdf#page=11), version dated 7 August 2014, `4.2, Theorem 4.2. [arXiv:1402.4880](https://arxiv.org/abs/1402.4880).
- Alexander D. Scott and Alan D. Sokal, [*The repulsive lattice gas, the independent-set polynomial, and the Lovász local lemma*](https://arxiv.org/pdf/cond-mat/0309352#page=10), Journal of Statistical Physics 118 (2005), 1151–1261, ``1.1 and 2.2.
- [Original tree calculation in this repository](https://github.com/gabrielareto/q-queens-c9/tree/b369ee0f7a48db8175cef5b60909f800bd9aeef5), 22 December 2026. Project initiated by Gabriel Arellano. Derivation, implementation and checks developed with ChatGPT. The calculations do not determine scientific priority.
