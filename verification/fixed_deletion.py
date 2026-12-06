"""Certify deletion of the edge on a smallest polar coordinate throughout L >= 339/100."""
from fractions import Fraction
from itertools import combinations, permutations

from tuned import single


def verify():
    total = Fraction(339, 100)
    root = tuple(
        tuple(1 - (4 - total) / k if j >= 4 - k else Fraction(1)
              for j in range(4))
        for k in range(1, 5)
    )
    orders = [order + (3,) for order in permutations(range(3))]
    cells = [(root, 0)]
    leaves = 0
    maximum_depth = 0
    while cells:
        cell, depth = cells.pop()
        assert all(sum(row) == total and tuple(sorted(row, reverse=True)) == row
                   for row in cell)
        maximum_depth = max(depth, maximum_depth)
        if all(single(tuple(tuple(row[j] for j in order) for row in cell))
               for order in orders):
            leaves += 1
            continue
        assert depth < 17, cell
        first, second = max(
            combinations(range(4), 2),
            key=lambda pair: sum(abs(a - b) for a, b in zip(cell[pair[0]], cell[pair[1]])),
        )
        midpoint = tuple((a + b) / 2 for a, b in zip(cell[first], cell[second]))
        for i in (first, second):
            cells.append((cell[:i] + (midpoint,) + cell[i + 1:], depth + 1))
    assert (leaves, maximum_depth) == (120, 17)
    print(f"Prescribed smallest-axis deletion: L >= {total}, {leaves} leaves, depth {maximum_depth}.")


if __name__ == "__main__":
    verify()
