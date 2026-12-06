"""Small exact-arithmetic routines for four-dimensional polar polytopes (Python 3.8+)."""
from fractions import Fraction
from functools import lru_cache, reduce
from itertools import combinations, permutations, product
from math import gcd, prod

AXES = tuple(tuple(int(i == j) for i in range(4)) for j in range(4))
SIGNS = tuple(product((-1, 1), repeat=4))
ALL_ROWS = (0, 1, 2, 3)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def antipodes(vectors):
    return tuple(vectors) + tuple(tuple(-x for x in v) for v in vectors)


def multiply(matrix, column):
    return tuple(dot(row, column) for row in matrix)


@lru_cache(None)
def signed_permutations(size):
    result = []
    for perm in permutations(range(size)):
        inversions = sum(perm[i] > perm[j] for i, j in combinations(range(size), 2))
        result.append((perm, (-1)**inversions))
    return result


@lru_cache(24000)
def minor(vectors, rows):
    return sum(sign * prod(vectors[j][rows[k]] for j, k in enumerate(perm))
               for perm, sign in signed_permutations(len(rows)))


def minor_maxima(extra):
    return tuple(max(abs(minor(vectors, rows)) for vectors in combinations(extra, n)
                     for rows in combinations(ALL_ROWS, n)) for n in range(1, 5))


def inverse(matrix):
    work = [list(map(Fraction, row + axis)) for row, axis in zip(matrix, AXES)]
    for k in ALL_ROWS:
        j = next(j for j in range(k, 4) if work[j][k])
        work[k], work[j] = work[j], work[k]
        work[k] = [a/work[k][k] for a in work[k]]
        for i in ALL_ROWS:
            if i != k:
                work[i] = [a-work[i][k]*b for a, b in zip(work[i], work[k])]
    return tuple(tuple(r[4:]) for r in work)


def face(extra, x):
    normals = antipodes(AXES + tuple(extra))
    assert max(dot(x, p) for p in normals) == 1
    active = tuple(p for p in normals if dot(x, p) == 1)
    assert any(minor(selection, ALL_ROWS) for selection in combinations(active, 4))
    return active


def badness_margin(active):
    # Positive means every diagonal has a strictly blocking normal.
    return min(max(dot(d, p) for p in active) for d in SIGNS)


def weight_interval(active, axis, sign, orientation=1):
    """Open interval in w>0. None as its upper endpoint denotes infinity."""
    lo, hi = Fraction(0), None
    for p in active:
        coeff = orientation*sign[axis]*p[axis]
        rest = orientation*sum(sign[j]*p[j] for j in ALL_ROWS if j != axis)
        if coeff == 0:
            if rest <= 0:
                return None
        elif coeff > 0:
            lo = max(lo, Fraction(-rest, coeff))
        else:
            bound = Fraction(-rest, coeff)
            hi = bound if hi is None else min(hi, bound)
    return (lo, hi) if hi is None or lo < hi else None


def _lcm(a, b):
    return a*b//gcd(a, b)


def vertices_and_bad_faces(extra):
    """Enumerate signed nonsingular active quadruples, identifying x with -x."""
    rows, rhs = [], []
    for p in AXES + tuple(extra):
        denominator = reduce(_lcm, (Fraction(v).denominator for v in p), 1)
        rows.append(tuple(int(v*denominator) for v in p))
        rhs.append(denominator)

    seen, bad = set(), []

    @lru_cache(None)
    def cofactor3(ids, coords):
        return minor(tuple(rows[i] for i in ids), coords)

    for ids in combinations(range(len(rows)), 4):
        adj = [[(-1)**(i+j)*cofactor3(ids[:i] + ids[i+1:], ALL_ROWS[:j]+ALL_ROWS[j+1:])
                for i in ALL_ROWS] for j in ALL_ROWS]
        det = dot(rows[ids[0]], tuple(r[0] for r in adj))
        if not det:
            continue
        for tail in product((-1, 1), repeat=3):
            signed_rhs = [rhs[i]*s for i, s in zip(ids, (1,) + tail)]
            numerator = multiply(adj, signed_rhs)
            values = [dot(numerator, p) for p in rows]
            if any(abs(val) > abs(det)*b for val, b in zip(values, rhs)):
                continue
            orientation = 1 if next(z for z in numerator if z) > 0 else -1
            common = reduce(gcd, numerator, abs(det))
            key = (tuple(orientation*z//common for z in numerator), abs(det)//common)
            if key in seen:
                continue
            seen.add(key)
            active = []
            for val, b, p in zip(values, rhs, rows):
                if abs(val) == abs(det)*b:
                    sign = 1 if orientation*val > 0 else -1
                    active.append(tuple(sign*t for t in p))
            if all(min(dot(d, p) for p in active) <= 0 for d in SIGNS):
                bad.append(tuple(active))
    return len(seen), bad


def minimum_distinct_axis_pairs(bad):
    """Exact T1p on this finite instance, allowing all sign patterns and both sides."""
    solutions = {0: 0}
    for axis in ALL_ROWS:
        masks = set()
        for tail in product((-1, 1), repeat=3):
            sign = tail[:axis] + (1,) + tail[axis:]
            intervals = [[q for orient in (1, -1)
                          for q in [weight_interval(active, axis, sign, orient)] if q]
                         for active in bad]
            cuts = sorted({Fraction(0)} | {z for pair in intervals for q in pair
                                          for z in q if z is not None})
            samples = [(a+b)/2 for a, b in zip(cuts, cuts[1:])] + [cuts[-1]+1]
            for w in samples:
                mask = sum(1 << i for i, pair in enumerate(intervals)
                           if any(lo < w and (hi is None or w < hi) for lo, hi in pair))
                masks.add(mask)
        updated = dict(solutions)
        for m, cost in solutions.items():
            for n in masks:
                union = m | n
                if cost+1 < updated.get(union, 5):
                    updated[union] = cost+1
        solutions = updated
    return solutions.get((1 << len(bad))-1)


def verify_whole_body(extra, directions, counts):
    total, bad = vertices_and_bad_faces(extra)
    assert (total, len(bad)) == counts[:2]
    assert all(any(min(dot(d, p) for p in active) > 0 for d in antipodes(directions))
               for active in bad)
    assert minimum_distinct_axis_pairs(bad) == counts[2]
    return counts
