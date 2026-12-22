# The second connected coefficient for queens and γ₉

22 December 2026 · Research material for mathematical review

The calculation gives **c(9,1) = −5697543507717955661/8505000** in Bill Parker’s labelled connected normalization. The coefficient γ₉(q;n) belongs to the **unlabelled** count and multiplies n^(2q−9). The calculation covers every fixed q. For q ≥ 5 its least period is 60. For q < 5 the coefficient is zero.

Read [Queens_gamma9.pdf](Queens_gamma9.pdf). Page 3 proves the exceptional half weight for a doubled pair. Page 5 gives the formula for c(k,1). Page 7 gives the complete table for γ₉. The LaTeX source is included.

## Reproduce

From the extracted directory, run Python 3.10 or later with assertions enabled. The scripts use only the standard library, perform exact rational computations and require no network access. Tested with CPython 3.12.16.

    python3 reproduce.py --full --workers 4

Omit the worker option for one process. Omit --full for a shorter check using the symmetry decomposition and the seven input generating functions. The recorded full run is in [audit_full.txt](audit_full.txt).

| To inspect | Command |
|---|---|
| Leading tree coefficients through k = 10 | python3 kernels/volumes.py 10 |
| Second coefficients through k = 9 using symmetries | python3 kernels/solve.py 9 4 |
| Direct evaluation by cycle length with 12 states | python3 direct/walks.py 9 |
| Exhaustive connected rank-k systems for k = 2…5, finite traces on boards 1…3 | python3 audit/finite.py 5 |
| Extra scalar check of the doubled pair using squared tree profiles | python3 audit/pair.py |
| Assembly from generating functions and tests of the 60 residues | python3 assembly/verify.py |
| Recompute the compact table | python3 assembly/gamma9.py --compact |
| Evaluate γ₉(9;9) using the saved compact table | python3 consulta.py 9 9 |

The scalar check is separate from the full run. Both integral implementations use the same mathematical reduction. The finite audit compares the reduction to all connected systems of rank k in its tested range. Neither implementation uses the target value as an input to cycle integration. The assembly step uses that value and the two leading tree coefficients. Only values through k = 8 can be checked against the seven source functions.

## Read the results

[cycles.tsv](cycles.tsv) breaks c(k,1) into signed contributions by cycle length. [assembly/theta9_compact.tsv](assembly/theta9_compact.tsv) stores the 14 rows from page 7. [assembly/theta9.tsv](assembly/theta9.tsv) expands the same numbers by residue. [assembly/README.md](assembly/README.md) documents normalization, exact extraction, factorization, recombination and data provenance. The example command gives −1315792518880655559691/237644668800000, a coefficient of the quasipolynomial.

## Origin and scope

Gabriel Arellano initiated the investigation using independent placements that allow several queens in one cell. ChatGPT developed the derivation, implementation and tests. The material awaits independent mathematical review. It has not been verified by a proof assistant. No priority claim is made.

- Bill Parker, [The top eight coefficients of the q-queens counting quasipolynomial, for every q](https://doi.org/10.5281/zenodo.25073358), Mind37, version 1.0.3, 10 December 2026, Theorem 2. The seven [input generating functions](https://github.com/Mind37/q-queens-coefficients/tree/7c585e29687776c4cd91ab73c224f81be3308dd4/data/queens) are redistributed unchanged under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
- Seth Chaiken, Christopher R. H. Hanusa and Thomas Zaslavsky, [A q-Queens Problem. II. The Square Board](https://people.math.binghamton.edu/zaslav/Tpapers/qqs2.pdf#page=11), version dated 7 August 2014, Theorem 4.2.
- [Earlier calculation of the leading coefficient of C₉](https://github.com/gabrielareto/q-queens-c9/tree/b369ee0f7a48db8175cef5b60909f800bd9aeef5), 2026.
