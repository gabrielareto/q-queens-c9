"""Small full-board targets from the project's own enumeration in records/."""
from itertools import combinations
from pathlib import Path
from csv import DictReader

with (Path(__file__).resolve().parents[1] / 'records' / 'placements.tsv').open() as fp:
    tab = {(int(row['n']), int(row['q'])): int(row['a_q']) for row in DictReader(fp, delimiter='\t')}
REFERENCE = [tuple(tab[n, q] for q in range(n+1)) for n in range(11)]
DIAGONAL = tuple(row[-1] for row in REFERENCE)


def direct(n, cells):
    def safe(x, y):
        return x[0] != y[0] and x[1] != y[1] and abs(x[0]-y[0]) != abs(x[1]-y[1])
    return tuple(sum(all(safe(x,y) for x,y in combinations(set_,2))
                     for set_ in combinations(cells,k)) for k in range(n+1))
