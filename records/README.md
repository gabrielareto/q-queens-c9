# Exact records and verification

All paths in commands are relative to the repository root. Fixed values are stored as decimal integers or reduced rational strings such as `-10/3`. For analysis use exact fractions. A spreadsheet may silently treat fractions as dates or long numerators as rounded numbers.

## Coefficient data

[coefficients.json](coefficients.json) contains the data needed for degree loss 0 through 9. Both the [reader](../coefficients.py) and the [rebuilder](rebuild.py) use Python 3.10+ and only the standard library. Arrays are indexed from zero.

| Object | Key | Semantics |
|---|---|---|
| `connected` | `(k, j)` | Coefficient of $n^{k+1-j}$ in $C_k(n)=k![t^k]\log\sum_q a_q(n)t^q$ |
| `theta` | `(i, m)` | Contribution at loss $i$ with exactly $m$ labels in components of size two or more, before restoring singletons |
| `period` and `values` | each record | `values[n % period]` is the exact weight for board side $n$ |

There are 39 connected records with $k\ge1$, $0\le j\le k+1$ and $k-1+j\le9$. The loss is $k-1+j$. Requests beyond this domain are rejected. There are 72 nonzero theta records. A missing theta entry in the declared range means zero. Within each row of values, the period is the smallest repeating length of the 60 reconstructed residues.

Contract the theta array by

$$
\gamma_i(q;n)=\sum_{m=0}^{\min(2i,q)} \frac{\theta_{i,m}(n)}{(q-m)!}.
$$

The result multiplies $n^{2q-i}$ in the count of unlabelled placements. For $i>2q$ the coefficient is zero. Reading from the root,

```python
from coefficients import connected, gamma
from fractions import Fraction

assert connected(3, 3, 2) == -20
assert connected(3, 3, 1) == -23
assert gamma(0, 4, 8) == Fraction(1, 24)
assert sum(gamma(i, 4, 8) * 8**(8-i) for i in range(9)) == 34568
```

This last sum is complete because $2q=8$. For $q\ge5$ terms of degree loss greater than nine fall outside the data.

### The compact tables

For [theta8.tsv](../theta8.tsv) and [theta9_compact.tsv](../gamma9/assembly/theta9_compact.tsv) put $r_j=n\bmod j$ and take $E=F=G=0$ when absent. On a given row use

$$
\theta_{i,m}(n)=A+B(-1)^n+C\mathbf1_{3\mid n}+D(0,1,-1)_{r_3}
+(E,F,-E,-F)_{r_4}+G(2,0,-1,-1,0)_{r_5}.
$$

Select tuple entries from index zero. For $\gamma_9(9;9)$ an equivalent recipe is to take row `r=9` of [theta9.tsv](../gamma9/assembly/theta9.tsv), divide columns `m5` to `m9` by $24,6,2,1,1$ respectively and sum. In [cycles.tsv](../gamma9/cycles.tsv) the columns `m2` to `m9` instead count labels **on the cycle**. Those entries are signed and already include $k!$. Empty cells indicate impossible lengths.

## Evidence and dependencies

| Record or claim | Direct input and calculation | Check and limitation |
|---|---|---|
| `singleton` | One queen has $n^2$ choices. | Exact identity. |
| `input-gf` | [Parker's seven files](../gamma9/assembly/data) for sizes 2–8, partial fractions and formal log. | [verify.py](../gamma9/assembly/verify.py) checks residual pole orders after subtraction. Original generating functions are inputs. |
| `trees` | [Discrete line sums](trees.py) and [continuous integration](../volumes.py). | Two arithmetic grids starting at 1 and 2, step 16, through $k=10$. Both rely on the same rank argument. |
| `one-cycle` | [Explicit parity](../gamma9/direct/walks.py) and [symmetry sectors](../gamma9/kernels/solve.py). | Exact agreement through $k=9$. Both rely on the one-cycle reduction. The [separate scalar check](../gamma9/audit/pair.py) reuses the tree profiles. |
| Reduction by rank | [All connected systems of rank k](../gamma9/audit/finite.py) for $k=2,3,4,5$. | Weight equality on 1, 36, 1,356 and 57,160 subspaces respectively. Finite trace totals checked directly on sides 1, 2 and 3. |
| Loss 8 and 9 | Reassemble connected terms and remove singleton factor. | Tests compare all compact table rows. At loss 9 a multiset sum also checks all $14\times60$ entries. Input values for sizes 9 and 10 cannot be confirmed by data for sizes at most 8. |

The `source` field identifies the input used in rebuilding. A smaller leading or second coefficient may also be reproduced by the tree or cycle method. The numerical tests and derivations were developed with ChatGPT. No machine-checked proof is asserted.

```sh
python3 records/rebuild.py
python3 verify.py
python3 verify.py --full --workers 4
```

The first command reconstructs the JSON and compares it exactly. `python3 records/rebuild.py --print` emits the same data. The second runs the lookup and assembly checks, including $qa_q=\sum_{k=1}^q C_k a_{q-k}/(k-1)!$ in degree-loss coordinates through $q=19$ and all 60 residues. The third recomputes the tree and cycle inputs. The [standalone cycle directory](../gamma9/README.md) includes its own identical copy of [the profile integrator](../gamma9/kernels/volumes.py) for reuse without the rest of the repository.

For the original calculation see [c9.py](../c9.py), [its output](../checks.txt), [integral results](../volumes.txt), and [the six-residue check](../check_table.log). The optional original cross-check uses a trusted checkout of [Parker's code](https://github.com/Mind37/q-queens-coefficients/tree/7c585e29687776c4cd91ab73c224f81be3308dd4) with `python3 check_table.py /path/to/q-queens-coefficients`. The new checks above work without that checkout.

## Whole-board counts

[placements.tsv](placements.tsv) records 136 integers from the project's direct enumeration, indexed by side `n` and number of queens `q`, for $0\le q\le n\le15$. The empty board has one empty placement. The corresponding flattened index for [OEIS A348129](https://oeis.org/A348129) is $n(n+1)/2+q$. The diagonal is [A000170](https://oeis.org/A000170). These are comparison links. No submission or extension status is implied.

[triangle.cpp](triangle.cpp) traverses rows in order. Leave a row empty or take any column outside the current column and diagonal masks. The first occupied row among the first four can be reflected, doubling a noncentral choice. If all four are empty no reflection is used. On the final two rows the program counts all pairs of available columns except equal columns and differences of one. These three exclusions are disjoint. The fixed arrays and integer ranges are intended for $n\le15$.

A short reproduction, using a C++17 compiler with the GCC bit-count builtins, is

```sh
g++ -O3 -std=c++17 records/triangle.cpp -o triangle
./triangle 11
```

The program prints the flattened index and value in row order. For the entire file use `./triangle 15`. The later rows are substantially more expensive. OpenMP is optional. During this repository update the traversal was rerun through $n=12$. Sides 13–15 are retained from the earlier traversal. [rebuild.py](rebuild.py) checks all 112 entries for sizes 2–8 and sides 0–15, including zeros for $q>n$, by formal series division. That check does not cover every interior value of the last three rows.

## Attribution

Bill Parker, [*The top eight coefficients of the q-queens counting quasipolynomial, for every q*](https://doi.org/10.5281/zenodo.25073358), Mind37, version 1.0.3 (2026), Theorem 2 and Table 2. The [seven generating functions](https://github.com/Mind37/q-queens-coefficients/tree/7c585e29687776c4cd91ab73c224f81be3308dd4/data/queens) are unchanged, with [their Git blob IDs](../gamma9/assembly/data/origen.tsv), under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The [derivation](../docs/connected-coefficients.md) distinguishes those inputs from calculations in this repository.
