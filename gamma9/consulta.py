"""Evalúa el coeficiente de n^(2q-9) con la tabla de 14 filas. Python 3.10+."""
import argparse
from csv import DictReader
from fractions import Fraction
from math import factorial
from pathlib import Path


def gamma9(q: int, n: int) -> Fraction:
    """q es el número de reinas y n el lado del tablero. Resultado exacto."""
    if q < 0 or n < 1:
        raise ValueError("Se requiere q >= 0 y n >= 1.")
    result = Fraction(0)
    path = Path(__file__).resolve().parent / "assembly" / "theta9_compact.tsv"
    with path.open(encoding="utf-8", newline="") as src:
        for row in DictReader(src, delimiter="\t"):
            m = int(row["m"])
            if m > q:
                continue
            a, b, c, d, e, f, g = (Fraction(row[name]) for name in "ABCDEFG")
            theta = (a + b * (-1)**n + c * (n % 3 == 0) + d * (0, 1, -1)[n % 3]
                     + (e, f, -e, -f)[n % 4] + g * (2, 0, -1, -1, 0)[n % 5])
            # Las q-m reinas restantes son componentes de una sola pieza.
            result += theta / factorial(q - m)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("q", type=int, help="número de reinas, q >= 0")
    parser.add_argument("n", type=int, help="lado del tablero, n >= 1")
    args = parser.parse_args()
    if args.q < 0 or args.n < 1:
        parser.error("Se requiere q >= 0 y n >= 1.")
    print(gamma9(args.q, args.n))
