"""Reproduce the finite parts of the Round 3 arguments with Python's standard library."""
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import comb, lcm, prod


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def neg(x):
    return tuple(-a for a in x)


def rep(x):
    return max(x, neg(x))


AXES = tuple(tuple(int(i == j) for i in range(4)) for j in range(4))
DIAGONALS = tuple(product((-1, 1), repeat=4))
EDGES = tuple(d for d in product((-1, 0, 1), repeat=4) if d.count(0) == 1)
SIGNS = tuple((p, (-1)**sum(p[i] > p[j] for i, j in combinations(range(4), 2)))
              for p in permutations(range(4)))


def det(rows):
    return sum(sign * prod(rows[i][p[i]] for i in range(4)) for p, sign in SIGNS)


def body_vertices(rows):
    """Cramer's rule for all four independent active slabs and their signs."""
    integer = []
    for row in rows:
        scale = lcm(*(F(x).denominator for x in row))
        integer.append((tuple(int(x * scale) for x in row), scale))
    vertices = set()
    frames = []
    for ids in combinations(range(len(rows)), 4):
        mat = [integer[i][0] for i in ids]
        volume = det(mat)
        den = [integer[i][1] for i in ids]
        assert abs(volume) <= prod(den)
        if abs(volume) == prod(den):
            frames.append(ids)
        if not volume:
            continue
        for rest in product((-1, 1), repeat=3):
            rhs = [s * k for s, k in zip((1,) + rest, den)]
            nums = [det([row[:j] + (v,) + row[j + 1:] for row, v in zip(mat, rhs)])
                    for j in range(4)]
            if all(abs(dot(row, nums)) <= abs(volume) * k for row, k in integer):
                vertices.add(rep(tuple(F(x, volume) for x in nums)))
    return vertices, frames


def active(rows, x):
    return [q for row in rows for q in (row, neg(row)) if dot(q, x) == 1]


def missed(faces, directions):
    return {v for v, face in faces.items() if not any(
        all(dot(q, d) > 0 for q in face) for d in directions)}


def delete(directions, pair):
    return [d for d in directions if d not in (pair, neg(pair))]


def replace(directions, old, new):
    assert old in directions and neg(old) in directions
    return delete(directions, old) + [new, neg(new)]


def cube_centroid_tests(vertices, rows, directions):
    # A face with no lit vertex has only missed cube vertices. Every point
    # in its relative interior has the same active normals as their barycenter.
    corners = [p for v in vertices if all(abs(i) == 1 for i in v) for p in (v, neg(v))]
    for k in range(2, len(corners) + 1):
        for group in combinations(corners, k):
            y = tuple(F(sum(a), k) for a in zip(*group))
            face = active(rows, y)
            if face:
                assert not missed({y: face}, directions)


def example_audits():
    p = (1, F(2, 5), F(2, 5), F(3, 10))
    rows = list(AXES) + [p, (0, F(1, 2), F(1, 2), 1), (0, F(1, 2), F(1, 2), -1)]
    x = (F(1, 5), 1, 1, 0)
    a = (1, 1, 1, 0)
    b = (0, 1, 1, 1)
    tilt = (F(1, 10), 1, 1, F(9, 10))
    vertices, frames = body_vertices(rows)
    faces = {v: active(rows, v) for v in vertices}
    cubes = {v for v in vertices if all(abs(k) == 1 for k in v)}
    assert len(vertices) == 12 and len(frames) == 10 and len(cubes) == 2
    assert [d for d in EDGES if all(dot(q, d) > 0 for q in active(rows, x))] == [a]
    assert dot(rows[-2], tilt) == F(19, 10) and dot(rows[-1], tilt) == F(1, 10)
    assert {j for j in range(4) if sum(p) - 2*p[j] > 1} == {1, 2, 3}
    for j in (1, 2):
        remaining = delete(EDGES, tuple(int(i != j) for i in range(4)))
        assert missed(faces, remaining) == cubes
        cube_centroid_tests(vertices, rows, remaining)
    remaining = delete(EDGES, a)
    assert missed(faces, remaining) == cubes | {x}
    remaining = replace(remaining, b, tilt)
    assert missed(faces, remaining) == cubes
    for old in ((0, -1, 1, -1), (0, 1, -1, -1)):
        remaining = replace(remaining, old, (F(1, 10),) + old[1:])
    assert len(set(remaining)) == 30 and not missed(faces, remaining)

    shift = tuple(F(v - e, 10) for v, e in zip(p, AXES[0]))
    sheared = [tuple(v - row[0]*h for v, h in zip(row, shift)) for row in rows]
    assert max(sum(map(abs, row)) for row in sheared) == 2
    assert all((9*sheared[0][i] + sheared[4][i])/10 == AXES[0][i] for i in (1, 2, 3))
    assert all((sheared[5][i] - sheared[6][i])/2 == AXES[3][i] for i in range(4))
    for k in (1, 2):
        assert [i for i,n in enumerate(sheared) if abs(n[k]) == 1] == [k]
    y = (F(7, 25), 1, 1, 0)
    shear4 = (0, F(1, 100), F(1, 100), 0)
    shifted = [tuple(v - row[3]*h for v, h in zip(row, shear4)) for row in sheared]
    z = y[:3] + (dot(shear4, y),)
    assert min(dot(q, b) for q in active(shifted, z)) > 0
    print("Input example: 12 vertex pairs, 10 extremal generator bases, explicit 30 cover; first shear L=2.")

    p = (F(19, 20), F(81, 200), F(81, 200), F(1, 3))
    rows = list(AXES) + [p]
    rows += [(F(1, 10), F(49, 100), F(49, 100), F(99*s, 100)) for s in (-1, 1)]
    rows += [(0, F(c, 100), F(100-c, 100), F(2*s, 100)) for c in (1, 99) for s in (-1, 1)]
    vertices, frames = body_vertices(rows)
    assert len(vertices) == 32 and frames == [(0, 1, 2, 3)]
    L = sum(p)
    assert L == F(157, 75) and all(sum(map(abs, q)) < L for q in rows if q != p)
    assert max(abs(t) for row in rows[4:] for t in row) < 1
    assert {j for j in range(4) if L - 2*p[j] > 1} == {1, 2, 3}
    faces = {v: active(rows, v) for v in vertices}
    remaining = delete(EDGES, a)
    assert missed(faces, remaining) == {x}
    gap = max(min(dot(q, d) for q in faces[x]) for d in remaining)
    assert gap == -F(1, 100) and -gap / L == F(3, 628)
    for j in (1, 2):
        assert not missed(faces, delete(EDGES, tuple(int(i != j) for i in range(4))))
    assert not missed(faces, replace(remaining, b, tilt)) and not missed(faces, DIAGONALS)
    print("Strict example: 32 vertex pairs, unique max-det basis, L=157/75, margin=-1/100, radius=3/628.")


def section_lemma():
    """Check every dual support form for the four sorted cuts, then a primal extremizer."""
    forms = []
    for cut in range(1, 5):
        h_values = sorted({F(i, m) for m in (cut, 5-cut) for i in range(1, m)})
        options = []
        for h in h_values:
            gap_coeff = []
            for j in range(1, 5):
                m, i = (cut, j) if j <= cut else (5-cut, j-cut)
                gap_coeff.append(min(i, m*h) - i*h)
            options.append(gap_coeff)
        forms.append(options)
    weights = ((0,1,1,0), (1,4,5,3), (3,5,4,1), (0,3,0,2), (2,0,3,0),
               (1,0,0,1), (4,6,3,5), (0,1,1,1), (1,1,1,0), (3,2,4,2), (1,2,2,1))
    cases = 0
    for choice in product(*forms):
        assert any(all(12*dot(w, col) <= 5*sum(w) for col in zip(*choice)) for w in weights)
        cases += 1
    assert cases == 81
    z = (1, F(1,3), 0, -F(1,3), -1)
    distances = []
    for size in (1, 2):
        for S in combinations(range(5), size):
            d = tuple(5*int(i in S)-size for i in range(5))
            # Convex piecewise-linear distance reaches a minimum at a breakpoint.
            distances.append(min(sum(abs(v-t*u) for v,u in zip(z,d))/2
                                 for t in (F(z[i], d[i]) for i in range(5))))
    assert len(distances) == 15 and min(distances) == F(5, 6)
    print("Five coordinates: every one of 81 dual systems covered; primal minimum over 15 lines = 5/6.")


def bernstein(coeff, a, b):
    degree = len(coeff)-1
    power = [sum(coeff[j]*comb(j,i)*a**(j-i)*(b-a)**i for j in range(i,degree+1))
             for i in range(degree+1)]
    return [sum(power[j]*F(comb(k,j),comb(degree,j)) for j in range(k+1))
            for k in range(degree+1)]


def one_candidate():
    poly = (7, -22, 25, -28, 17, 50, 15)
    intervals = ((F(0), F(1,2)), (F(1,2), F(1)))
    assert all(min(bernstein(poly, a,b)) > 0 for a,b in intervals)
    # Polynomial identities: rational denominators are explicitly positive in the note.
    # After clearing them the first identity has bidegree at most (4,2),
    # the other identities have degree at most 8. Exact evaluation on larger
    # tensor grids determines all their coefficients (univariate interpolation).
    for k in range(1, 12):
        l = F(k, 12)
        t = 2/(1+l)
        s = t-1
        for j in range(1, 5):
            h = l*j/5
            b = s/(2-s*h)
            D = 2*(1+l)-(1-l)*h
            v = l-h
            diff = 2*(1-b*(2+l))**2 - (1-2*b)**2 + (b*h)**2
            cert = 8*l**3*(1+l) + 8*l*l*(1-l)*v + 2*(1-l)**2*v*v
            assert diff*D*D == cert
        b = s/(2-s*l)
        u0 = (1-b*(2+l))/(1-2*b)
        assert u0 == 2*(1+l)/(3+l)
        u = (t+1/b-(2+l))/(1/b-1)
        assert u == 2*(l**3+2*l*l+1)/(1+l)**3
        assert (u*(2*u-t)-F(1,2))*2*(1+l)**6 == sum(c*l**i for i,c in enumerate(poly))
    print("Single candidate: two signed witness identities, crossing polynomial and both Bernstein intervals verified.")


def direct_subclass_checks():
    value = lambda u: (14*u+3)/17 + 3/(34*u)
    assert value(F(11,14)) == F(175,187) < 1
    assert value(F(7,8)) == F(475,476) < 1
    assert F(7,8)*(F(7,4)-F(20,17)) == F(273,544) > F(1,2)
    ranges = (
        (F(2,15), F(11,13), F(9,10), F(17,10), F(9,20), F(1333,1350)),
        (F(1,5), F(3,4), F(17,20), F(53,30), F(5,12), F(424,425)),
        (F(5,28), F(3,4), F(6,7), F(7,4), F(17,40), F(2321,2352)),
    )
    for b, low, high, lead, offset, expected in ranges:
        assert (1-2*b)/(1-b) >= low
        assert lead*high**2-high-offset > 0 and 2*lead*high-1 > 0
        assert max((1-b)*u + b + b/(2*u) for u in (low, high)) == expected < 1
    p = (F(7,10),)*3 + (0,)
    rows = list(AXES) + [p, (F(1,10), F(11,20), -F(11,20), F(7,10))]
    vertices, frames = body_vertices(rows)
    assert len(vertices) == 18 and len(frames) == 1
    faces = {v: active(rows,v) for v in vertices}
    remaining = delete(EDGES, (1,1,1,0))
    assert missed(faces, remaining) == {v for v in vertices if all(abs(i) == 1 for i in v)}
    cube_centroid_tests(vertices, rows, remaining)

    p = tuple(F(v,100) for v in (99,98,97,96))
    rows = list(AXES) + [p]
    vertices, frames = body_vertices(rows)
    faces = {v: active(rows,v) for v in vertices}
    assert len(vertices) == 15 and len(frames) == 1
    directions = []
    for size in (1,2):
        for S in combinations(range(5), size):
            d = tuple(F(5*int(i in S)-size, p[i]) for i in range(4))
            directions.extend((d, neg(d)))
    assert len(set(directions)) == 30 and not missed(faces, directions)
    rows = list(AXES) + [tuple(F(v,100) for v in (99,99,81,81))]
    assert sum(rows[-1]) == F(18,5)
    vertices, frames = body_vertices(rows)
    faces = {v: active(rows,v) for v in vertices}
    assert missed(faces, remaining) == {v for v in vertices if all(abs(i) == 1 for i in v)}
    cube_centroid_tests(vertices, rows, remaining)
    print("Three-coordinate and L >= 18/5 bounds: rational endpoint tests and three direct polytope checks passed.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("The checks require Python assertions to be enabled.")
    example_audits()
    section_lemma()
    one_candidate()
    direct_subclass_checks()
