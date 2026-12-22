"""Check both TSVs, the small-q rational functions and all block products."""
from collections import Counter
from math import comb, prod
from gamma9 import (C90, C91, C100, DATA, ORDER, Q, components, expand, fac,
                    gamma9, inputs, lcm, mul, phi, poles, power, quotient, read, report)


def check_gf(q, predicted):
    # The GF of our top terms has denominator w=(1-z^L)^(2q+1).
    # Subtract it directly from P/D and bound all poles of the difference.
    p, d = read(q)
    k, gap = 2 * q + 1, max(0, 2 * q - ORDER)
    L = len(predicted)
    scale = lcm(*(x.denominator for row in predicted for x in row))
    coeff = [[int(scale * x) for x in row[:k]] for row in predicted]
    seq = [sum(x * n**(2*q-i) for i, x in enumerate(coeff[n % L])) for n in range(k * L)]
    w = [0] * (k * L + 1)
    w[::L] = [(-1)**j * comb(k, j) for j in range(k + 1)]
    numerator = mul(w, seq)[:k * L]
    delta = [scale * x for x in mul(p, w)]
    for i, x in enumerate(mul(numerator, d)):
        delta[i] -= x
    while delta and not delta[-1]:
        delta.pop()
    if not gap:
        assert not delta
    else:
        delta = quotient(delta, power([1] + [0] * (L - 1) + [-1], k - gap))
        for j, e in poles(p, d).items():
            if L % j == 0:
                delta = quotient(delta, power(phi(j), e))
            else:
                assert e <= gap
    print(f"q={q}  L={L}  residual pole orders <= {gap}  OK")


def blocks(budget, first=2):
    # Multisets of non-singletons of size <= 8 with sum(s-1) <= budget.
    yield ()
    for s in range(first, min(8, budget + 1) + 1):
        for rest in blocks(budget - s + 1, s):
            yield (s,) + rest


def direct(b):
    # B_s = C_s/(s-1)! in degree-drop coordinates. Sum products without
    # differentiating the exponential. Add the three large-size cases separately.
    row = [Q(0)] * 19
    for sizes in blocks(ORDER):
        p = [Q(1)]
        for s in sizes:
            p = mul(p, b[s])[:ORDER + 1]
        if len(p) > ORDER:
            den = prod(sizes) * prod(fac(k) for k in Counter(sizes).values())
            row[sum(sizes)] += p[ORDER] / den
    row[9] += C91 / fac(9)
    row[10] += C100 / fac(10)
    row[11] += C90 / fac(9) * Q(-5, 3)
    return row


def verify():
    rows = inputs()
    period = lcm(*(len(row) for row in rows.values()))
    first = (3, -73, Q(6440, 3), Q(-699793, 9), Q(152223586, 45),
             Q(-155253879829, 900), Q(307044584411492, 30375))
    table = []
    for r in range(period):
        b, u = expand(rows, r, C91)
        assert tuple(b[s][s] * fac(s - 1) for s in range(2, 9)) == first
        for q in rows:
            expected = rows[q][r % len(rows[q])]
            rebuilt = [sum(u[m][i] / fac(q-m) for m in range(q+1)) for i in range(10)]
            assert rebuilt == expected, (q, r)
        theta = [v[ORDER] for v in u]
        assert not any(theta[:5]) and theta == direct(b)
        table.append(theta)
    for q in range(2, 9):
        check_gf(q, rows[q])
    assert period == 60
    for compact, name in ((False, "theta9.tsv"), (True, "theta9_compact.tsv")):
        actual = "".join("\t".join(map(str, row)) + "\n" for row in report(table, compact))
        assert actual == (DATA.parent / name).read_text(), name
    # Primitive fourth- and fifth-root terms occur only at m=5.
    # A nonzero third-root term survives for every q>=5 since all C_m >= 0.
    comp = [components([row[m] for row in table]) for m in range(5, 19)]
    assert comp[0][2] > 0 and comp[0][4:] == (Q(29, 2), 2, Q(8, 5))
    assert all(c[2] >= 0 and not any(c[4:]) for c in comp[1:])
    print("c(s,1), s=2..8 =", *first)
    print("c(9,0), c(9,1), c(10,0) supplied =", C90, C91, C100)
    print("Multisets, both TSVs and period-60 test: OK")
    print("gamma_9(9;9) =", gamma9(table, 9, 9))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    verify()
