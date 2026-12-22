# The leading coefficient of C₉ for nonattacking queens

For the ordinary square board, in [Bill Parker's notation](https://github.com/Mind37/q-queens-coefficients/blob/7c585e29687776c4cd91ab73c224f81be3308dd4/paper/gamma-paper.pdf), the calculation gives

$$
c_{9,0}=[n^{10}]C_9(n)=\frac{315730076277}{10}.
$$

Parker's [Section 6](https://github.com/Mind37/q-queens-coefficients/blob/7c585e29687776c4cd91ab73c224f81be3308dd4/paper/gamma-paper.md#remarks) identifies this number as the additional input needed for $\gamma_8(q;n)$. A connected component of size nine uses all eight degrees of loss. For $q\geq 9$ its contribution is therefore

$$
\frac{c_{9,0}}{9! (q-9)!}=\frac{15034765537}{172800 (q-9)!}.
$$

Smaller connected components supply the remaining terms. The [two-page note](Queens_C9_check.pdf) gives the argument and [theta8.tsv](theta8.tsv) gives the full coefficient table.

**Provenance.** Gabriel Arellano initiated this calculation by asking how to count placements starting from independent draws of board cells with replacement. ChatGPT developed the derivation, wrote the programs and ran the checks under his direction. Arellano has not independently verified the proof. This repository records the calculation for inspection and reuse.

## Reproduce the number

From this directory, run the following with Python 3.10 or later and assertions enabled. Both programs use only the standard library and require no downloads.

```sh
python3 c9.py
python3 volumes.py 9
```

- [c9.py](c9.py) computes integer line sums on eleven boards. It checks $C_1$ and the leading terms of $C_2$ through $C_8$ from Parker's Table 2, then prints the fraction above. See [the full output](checks.txt).
- [volumes.py](volumes.py) integrates piecewise polynomials on the continuous square using rational arithmetic. The last two entries of [the final row](volumes.txt) are the integral $15034765537/19200$ and the coefficient $315730076277/10$.

The two evaluations share the incidence-tree argument. Agreement checks the arithmetic and the evaluation methods. The common combinatorial step still needs a mathematical argument.

## Why the leading term comes from trees

Let $a_q(n)$ count placements of $q$ indistinguishable, mutually nonattacking queens on an $n\times n$ board. Distinct placements related by board symmetries count separately. Put $a_0(n)=1$ and

$$
C_s(n)=s!\,[t^s]\log\left(\sum_{q\geq 0} a_q(n)t^q\right).
$$

Draw $s$ labelled cells independently, allowing repeats. A legal placement has distinct values of each of $x,y,x+y,x-y$. Apply partition inversion separately to these four projections. A block $B$ imposes equality of one projection and has weight $(-1)^{|B|-1}(|B|-1)!$. Multiplying the probability by $n^{2s}$ counts labelled draws. Taking the logarithm retains the connected systems.

Make an incidence graph with one vertex per label and one per nonsingleton block, joining each block to its labels. To see the rank, replace each block by a tree of equalities among its labels, coloured by projection. A spanning tree on the labels leaves two free root coordinates and one displacement along each edge, hence $s+1$ free coordinates.

Any extra edge has a tree path containing an edge of a different colour. Otherwise it would close a cycle inside the tree chosen for a single block of one partition. Varying the displacement on the differently coloured edge changes the extra equality, so that equality removes at least one more degree of freedom. Only **incidence trees** can contribute at degree $s+1$. Three labels on a common row illustrate the distinction. Their three pairwise attacks form a triangle, while their single row block forms a star in the incidence graph.

Root at label 1. Ordering the children of each block accounts for its factorial weight. Turn each ordered list into a chain of its colour. The inverse groups maximal single-colour chains into blocks. Each vertex now has at most one outgoing edge per colour. With $L_d$ summing over the entire line of colour $d$ through a cell $v$, including $v$, the four child choices give

$$
H_v(t)=\prod_d\bigl(1+t(L_d H)(v)\bigr),\qquad
T_s(n)=\sum_v [t^{s-1}] H_v(t).
$$

The sign and the assignments of the remaining labels give $C_s(n)=(-1)^{s-1}(s-1)!T_s(n)+O_s(n^s)$. Page 2 of the [note](Queens_C9_check.pdf) shows why a step of 16 suffices for the tenth difference and why both evaluations use the same lattice normalization.

## Recover the coefficient for any q

In [theta8.tsv](theta8.tsv), each row $m$ gives four rational numbers $A,B,C,D$. Set $\chi(n)$ to $0,1,-1$ for residues $0,1,2$ modulo 3, respectively. Then

$$
\theta_{8,m}(n)=A+B(-1)^n+C\,\mathbf{1}_{3\mid n}+D\chi(n),\qquad
\gamma_8(q;n)=\sum_{m=4}^{\min(q,16)}\frac{\theta_{8,m}(n)}{(q-m)!}.
$$

An empty sum is zero. This gives the coefficient of $n^{2q-8}$ in $a_q(n)$. For example, the constant part of row 9 is $6825806088179/32659200$, of which $15034765537/172800$ comes from $C_9$.

An optional cross-check uses a trusted local copy of [Parker's code and data at the tested commit](https://github.com/Mind37/q-queens-coefficients/tree/7c585e29687776c4cd91ab73c224f81be3308dd4).

```sh
python3 check_table.py /path/to/q-queens-coefficients
```

[check_table.py](check_table.py) imports the original pole and polynomial routines and reads the seven generating functions for $q=2,\ldots,8$. It recovers the smaller connected contributions, inserts the value computed by `c9.py` and tests all 13 rows in all six residue classes modulo 6. See [the expected output](check_table.log). This tests the assembly of the table conditional on the size-nine input.

## Reference and citation

Bill Parker (Mind37), [*The top eight coefficients of the q-queens counting quasipolynomial, for every q*](https://github.com/Mind37/q-queens-coefficients/blob/7c585e29687776c4cd91ab73c224f81be3308dd4/paper/gamma-paper.pdf), 10 December 2026, Theorem 2, Table 2 and Section 6. [Code and data, version 1.0.3](https://doi.org/10.5281/zenodo.25073358).

Suggested reference for this calculation, with the commit identifier of the version used:

> *The leading coefficient of C₉ for nonattacking queens*. Reproducibility materials initiated by Gabriel Arellano, 2026. [gabrielareto/q-queens-c9](https://github.com/gabrielareto/q-queens-c9).
