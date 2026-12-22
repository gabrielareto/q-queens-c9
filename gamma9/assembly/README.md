# The coefficient γ₉(q;n)

For unlabelled queens with board symmetries counted separately, γ₉ is the coefficient of n^(2q−9) in the counting quasipolynomial. Set it to zero for q < 5. For all nonnegative q,

    γ₉(q;n) = ∑_{m=5}^{min(q,18)} θ₉,ₘ(n) / (q−m)!

An empty sum is zero. In `theta9.tsv`, select the row r = n mod 60 and read columns m5 through m18. Equivalently, each row m of `theta9_compact.tsv` gives

    θ₉,ₘ(n) = A + B(−1)^n + C[3 divides n] + D(0,1,−1)[n mod 3]
            + (E,F,−E,−F)[n mod 4] + G(2,0,−1,−1,0)[n mod 5].

Tuple indices start at zero. The compact form is checked against every residue after the calculation.

## Reproduction

Use Python 3.10 or later with the standard library from this directory. The first two commands print the two TSVs. The third evaluates γ₉(9;9) with an explicit c(9,1). The fourth verifies the supplied files and the calculation.

    python3 gamma9.py
    python3 gamma9.py --compact
    python3 gamma9.py -5697543507717955661/8505000 9 9
    python3 verify.py

The third command gives −1315792518880655559691/237644668800000. This is one coefficient of the counting formula. For another c(9,1), pass its signed integer or fraction as the first positional argument, optionally followed by q and n. In Python, use `table = solve(c91)` and then `gamma9(table, q, n)` from `gamma9.py`. Use a `Fraction` for a nonintegral argument.

## Inputs outside the seven generating functions

Write c(s,j) for the coefficient of n^(s+1−j) in the labelled connected contribution Cₛ. The calculation uses deg Cₛ ≤ s+1 and the following three inputs from the accompanying connected calculations. The defaults and tables are conditional on these values being constant across n.

| Input | Value | Contribution at drop 9 |
|---|---:|---|
| c(9,0) | 315730076277/10 | θ₉,₁₁ receives (−5/3)c(9,0)/9! |
| c(9,1) | −5697543507717955661/8505000 | θ₉,₉ receives c(9,1)/9! |
| c(10,0) | −21218347318726/11 | θ₉,₁₀ receives c(10,0)/10! |

The q ≤ 8 checks cannot verify those three inputs. Changing c(9,1) by Δ adds Δ/(9!(q−9)!) to γ₉ for q ≥ 9 and leaves all smaller q unchanged.

## Exact extraction

Each data file gives P(z) and D(z), one line each, in ascending degree. A pole of multiplicity e contributes degrees at most e−1 in n. To keep the terms of degree ≥ 2q−9, retain e ≥ max(1,2q−8). The code divides D by cyclotomic polynomials of orders 1 through 21, requires the remaining factor to be 1, and checks that none divides P. The resulting retained multiplicities are

| q | Order 1 | Order 2 | Order 3 | Order 4 | Order 5 | lcm of orders retained |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 5 | — | — | — | — | 1 |
| 3 | 7 | 2 | — | — | — | 2 |
| 4 | 9 | 4 | 2 | — | — | 6 |
| 5 | 11 | 6 | 4 | 2 | 2 | 60 |
| 6 | 13 | 8 | 6 | 4 | 4 | 60 |
| 7 | 15 | 10 | 8 | 6 | 6 | 60 |
| 8 | 17 | 12 | 10 | 8 | 8 | 60 |

For H = Φⱼ^e, compute R = P(D/H)⁻¹ mod H by the polynomial Euclidean algorithm. The partial fraction R/H equals T(z)/(1−zʲ)^e with deg T < je. Each monomial Tₜzᵗ contributes Tₜ times binom((n−t)/j+e−1,e−1) on its residue n ≡ t mod j and zero elsewhere. For 0 ≤ n < t on that residue the same binomial polynomial vanishes. The procedure uses only rational arithmetic.

## Assembly and verification

Let x mark the drop i from the maximum degree 2s and let y mark s. Work modulo x¹⁰ for each residue. Put Aₛ = ∑ᵢ γᵢ(s;n)xⁱ, A₀ = A₁ = 1, and A = ∑ₛ Aₛyˢ. By the connected exponential formula,

    Bₛ = s [yˢ] log A = ∑ⱼ c(s,j) x^(s−1+j)/(s−1)!
    Bₛ = s Aₛ − ∑_{j=1}^{s−1} Bⱼ A_{s−j}.

After recovering B₁ through B₈, insert B₉ and B₁₀ from the table above. Larger connected blocks cost at least ten powers of x. Remove the singleton term by setting U = exp(−y)A. Then U₀ = 1 and

    m Uₘ = ∑_{s=2}^{min(m,10)} Bₛ U_{m−s},     θ₉,ₘ = [x⁹] Uₘ.

Each nonsingleton block costs at least half its size in x, so m ≤ 18. A size-nine block at drop eight can pair with a size-two block at drop one. The latter contributes c(2,0)/2! = −5/3. Restoring exp(y) gives the factorial denominator in γ₉.

The verifier subtracts the reconstructed top terms from each P/D using their common denominator (1−zᴸ)^(2q+1) for the top terms, with L from the last column. Exact division confirms that all residual poles have multiplicity ≤ max(0,2q−9). For q ≤ 4 it checks identical equality. It also recovers the small-q terms from U, compares the full θ₉ table with a direct sum over block multisets, and checks both files. These checks use the same seven input functions.

For q ≥ 5 the least period is 60. The order-four and order-five components occur only at m=5 and are both nonzero. The order-three component survives because C is positive at m=5 and nonnegative thereafter. Multiplication by the positive factorial weights preserves these conclusions. The coprime primitive orders 3, 4 and 5 force a multiple of 60, and the table supplies the upper bound.

## Data attribution

Bill Parker, *The top eight coefficients of the q-queens counting quasipolynomial, for every q*, Mind37, 10 December 2026. [Manuscript](https://mind37.com/computational-worlds/results/coefficients-paper.pdf) · [version 1.0.3](https://doi.org/10.5281/zenodo.25073358) · [source at commit 7c585e29687776c4cd91ab73c224f81be3308dd4](https://github.com/Mind37/q-queens-coefficients/tree/7c585e29687776c4cd91ab73c224f81be3308dd4/data/queens).

The seven files `data/gf_q2.txt` through `data/gf_q8.txt` are unchanged copies distributed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The source credits OEIS results for q=2…6 and Parker’s seven- and eight-queens computations for q=7,8. The program checks each Git blob ID against `data/origen.tsv`.
