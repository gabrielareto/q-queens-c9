# Counting nonattacking queens with trees and cycles

How many sets of $q$ queens can share an $n\times n$ board without attacking? This repository studies the coefficients of that count. **For any fixed component size $k$, trees give the leading connected coefficient and a single cycle with trees attached gives the second.** Combining these calculations with [Bill Parker's data](https://github.com/Mind37/q-queens-coefficients/tree/7c585e29687776c4cd91ab73c224f81be3308dd4/data/queens) yields formulas for $\gamma_8$ and $\gamma_9$ for every $q$.

[Two-page tree note](Queens_C9_check.pdf) · [Eight-page cycle note](gamma9/Queens_gamma9.pdf) · [Full derivation](docs/connected-coefficients.md) · [Exact data and conventions](records/README.md) · [Guía en español](gamma9/LEEME.md)

## Three numbers and where they enter

Let $a_q(n)$ count placements of indistinguishable queens. Distinct symmetric images count separately. Take $a_0(n)=1$. In Parker's notation,

$$
C_k(n)=k![t^k]\log\left(\sum_{q\ge0}a_q(n)t^q\right),\qquad
\gamma_i(q;n)=[n^{2q-i}]a_q(n).
$$

Read coefficients in the polynomial constituent for the residue of $n$. The connected quantities $C_k$ carry label factorials. The $\gamma_i$ refer to unlabelled placements.

| Connected coefficient | Exact value | Role |
|---|---:|---|
| $c_{9,0}=[n^{10}]C_9(n)$ | $315730076277/10$ | Original tree calculation for $\gamma_8$. Also pairs with $C_2$ in $\gamma_9$. |
| $c_{10,0}=[n^{11}]C_{10}(n)$ | $-21218347318726/11$ | Same tree formula at size ten. |
| $c_{9,1}=[n^9]C_9(n)$ | $-5697543507717955661/8505000$ | One cycle at size nine completes the inputs for $\gamma_9$. |

The original result remains at its [first citable snapshot](https://github.com/gabrielareto/q-queens-c9/tree/b369ee0f7a48db8175cef5b60909f800bd9aeef5). The repository keeps that address and its original file paths.

## Try it

Run from the root with Python 3.10 or later, standard library only. Each command reads a small local table and prints an exact fraction. The last argument is the board side.

```sh
python3 coefficients.py connected 9 1 9
python3 coefficients.py gamma 8 9 9
python3 coefficients.py gamma 9 9 9
```

The last command returns $-1315792518880655559691/237644668800000$. This is the coefficient of $n^9$ for nine queens when $n\equiv9\pmod{60}$. The **complete count** on a $9\times9$ board is 352. A fixed number of leading terms can give a poor approximation when $q=n$.

## Why the leading term comes from trees

Start with independent draws of labelled cells, allowing repeats. A legal tuple has no repeated value of $x,y,x+y,x-y$. Group equalities of each direction into blocks. Connect each block to its labels. Three queens on a common row make a star in this incidence graph, even though their three pairs form a triangle of attacks.

A connected system on $k$ labels has at most $k+1$ degrees of freedom. Only trees attain that dimension. One degree lower, the proposed reduction counts a single cycle with trees attached. A forced coincidence of two queens is exceptional. Two directions already force the coincidence, yet the pair then shares all four lines. Inclusion and exclusion gives $6-4+1=3$ in place of six two-direction choices. [The proof](docs/connected-coefficients.md#u1-why-one-cycle-suffices) explains why the factor of one half persists with branches. The integral also keeps track of which diagonals meet on a cell.

## Recover the coefficient for any q

$$
\gamma_i(q;n)=\sum_{m=0}^{\min(2i,q)}\frac{\theta_{i,m}(n)}{(q-m)!}.
$$

Here $m$ counts labels in components of size at least two. The other $q-m$ queens supply the factorial. The [data guide](records/README.md) defines the tables and the formula for reading each residue.

| What to use | Where to start |
|---|---|
| $\gamma_8$ | [13 rows](theta8.tsv), period dividing 6 |
| $\gamma_9$ | [14 rows](gamma9/assembly/theta9_compact.tsv) or [all 60 residues](gamma9/assembly/theta9.tsv), least period 60 for $q\ge5$ |
| All $\gamma_0,\ldots,\gamma_9$ and their connected inputs | [Exact JSON records](records/coefficients.json) and [Python interface](coefficients.py) |
| The calculation at $k=9$ | [Contributions by cycle length](gamma9/cycles.tsv) and [assembly from generating functions](gamma9/assembly/README.md) |

## Reproduce the number

With assertions enabled, choose a check from the root. No network access is needed.

```sh
python3 c9.py
python3 volumes.py 10
python3 verify.py
python3 verify.py --full --workers 4
```

The first two commands evaluate trees by finite sums and by piecewise polynomial integration. The third rebuilds the coefficient records, checks the generating functions and tests assembly. The last adds the second integration method, two lattice grids, finite partition audits, frame checks and diagonal matching tests. Omit the worker option for one process.

The two exact cycle evaluations **share the same combinatorial reduction**. For $k=2,\ldots,8$ they match the values extracted from Parker's input functions. Those functions cannot check the new size-nine and size-ten inputs. See the [audit output](gamma9/audit_full.txt) and [scope of each check](records/README.md).

## Further derivations

- [Frames, shadow intersections and the logarithm](foundations/frames-and-overlaps.md) follows the initial probability model through three, four and five queens. It gives counterexamples to insufficient summaries and explains the enumeration retained by the $\Omega$ transform.
- [Trees, cycles and higher ranks](docs/connected-coefficients.md) gives the finite and continuous formulas for general $k$, a probabilistic interpretation, a parity test and the additional lattice terms needed at the next order.
- [Diagonal matchings](matchings/README.md) gives a separate finite sum for the entire count, including boards with forbidden cells. [Direct enumeration](records/README.md#whole-board-counts) supplies small-board checks.

## Reference and citation

Gabriel Arellano initiated the investigation using independent random placements with replacement. ChatGPT developed the derivations, programs and tests under his direction. Arellano has not independently verified the proofs. The extension to cycles is research material for review. No priority claim is made.

Bill Parker (Mind37), [*The top eight coefficients of the q-queens counting quasipolynomial, for every q*](https://github.com/Mind37/q-queens-coefficients/blob/7c585e29687776c4cd91ab73c224f81be3308dd4/paper/gamma-paper.pdf), 10 December 2026, Theorem 2, Table 2 and `6. [Version 1.0.3](https://doi.org/10.5281/zenodo.25073358). The seven [input files](gamma9/assembly/data) are reproduced unchanged under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

For a reproducible citation, append the identifier of the commit used.

> *Counting nonattacking queens with trees and cycles*. Reproducibility materials initiated by Gabriel Arellano and developed with ChatGPT, 2026. [gabrielareto/q-queens-c9](https://github.com/gabrielareto/q-queens-c9).
