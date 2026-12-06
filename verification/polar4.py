"""Exact bounded halfspace clipping in dimension four, using homogeneous integers."""
from functools import lru_cache, reduce
from itertools import combinations, product
from math import gcd
from fractions import Fraction


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def neg(a):
    return tuple(-x for x in a)


def rep(a):
    return max(tuple(a), neg(a))


axes = tuple(tuple(int(i == j) for i in range(4)) for j in range(4))
signs = tuple(product((-1, 1), repeat=4))


def primitive(a):
    g = reduce(gcd, a, 0)
    return tuple(t // g for t in a)


def hom(a):
    a = tuple(map(Fraction, a))
    den = 1
    for q in a:
        den = den * q.denominator // gcd(den, q.denominator)
    return primitive(tuple(int(q * den) for q in a) + (den,))


def affine(v):
    return tuple(Fraction(n, v[4]) for n in v[:4])


def hrep(v):
    return rep(v[:4]) + (v[4],)


def det3(a, b, c):
    return (a[0] * (b[1] * c[2] - b[2] * c[1])
            - a[1] * (b[0] * c[2] - b[2] * c[0])
            + a[2] * (b[0] * c[1] - b[1] * c[0]))


def cross(a, b, c):
    return tuple((-1)**i * det3(*(r[:i] + r[i+1:] for r in (a, b, c))) for i in range(4))


def clipped_vertices(slab_rows):
    """Vertices of Q intersected with |p.x| <= 1. Rows encode (den*p,den)."""
    facets = [s for e in axes for s in (e, neg(e))]
    points = {v + (1,): sum(1 << (2*j + int(v[j] < 0)) for j in range(4)) for v in signs}

    @lru_cache(None)
    def has_rank_three(bits):
        ids = [i for i in range(bits.bit_length()) if (bits >> i) & 1]
        return any(any(cross(facets[i], facets[j], facets[k])) for i,j,k in combinations(ids, 3))

    for h in sorted(set(map(hrep, slab_rows)) - {hom(e) for e in axes}):
        for row in (h[:4], neg(h[:4])):
            bit = 1 << len(facets)
            facets.append(row)
            inside, outside, next_points = [], [], {}
            for v, active in points.items():
                gap = h[4] * v[4] - dot(row, v[:4])
                if gap == 0:
                    next_points[v] = active | bit
                elif gap > 0:
                    inside.append((v, active, gap))
                    next_points[v] = active
                else:
                    outside.append((v, active, -gap))
            for u, au, gu in inside:
                for v, av, gv in outside:
                    shared = au & av
                    if has_rank_three(shared):
                        w = primitive(tuple(gv*x + gu*y for x,y in zip(u,v)))
                        next_points[w] = shared | bit
            points = next_points
    return tuple(sorted(set(map(hrep, points))))


def polar_max_frames(hrows):
    best, bases = Fraction(0), []
    for ids in combinations(range(len(hrows)), 4):
        a,b,c,d = (hrows[i] for i in ids)
        n = abs(dot(cross(a[:4], b[:4], c[:4]), d[:4]))
        den = a[4]*b[4]*c[4]*d[4]
        cmp = n*best.denominator - den*best.numerator
        if cmp > 0:
            best, bases = Fraction(n,den), [ids]
        elif cmp == 0 and n:
            bases.append(ids)
    return best, bases


def active_faces(vertices, normals):
    faces = {}
    for v in vertices:
        rows = []
        for p in normals:
            value = dot(v[:4], p[:4])
            assert abs(value) <= v[4]*p[4]
            if abs(value) == v[4]*p[4]:
                rows.append(primitive(p[:4] if value>0 else neg(p[:4])))
        faces[v] = frozenset(rows)
    return faces


def good(face, ray):
    return all(dot(p, ray)>0 for p in face)


def unlit(faces, rays=signs):
    return {v: f for v, f in faces.items() if not any(good(f, d) for d in rays)}


def finite_cover(masks, target):
    """Shortest list of (ray, mask), exact for the supplied family."""
    from collections import deque
    if target == 0:
        return ()
    maximal = sorted(masks, key=int.bit_count, reverse=True)
    reduced = []
    for m in maximal:
        if m and not any(m & t == m for t in reduced):
            reduced.append(m)
    seen = {0: ()}
    queue = deque([0])
    while queue:
        current = queue.popleft()
        for m in reduced:
            union = current | m
            if union not in seen:
                chain = seen[current] + (masks[m],)
                if union == target:
                    return chain
                seen[union] = chain
                queue.append(union)
    raise ArithmeticError("No cover with the supplied rays")


def cheap_cover(bad, bound=2):
    faces = list(bad.values())
    masks = {}
    rays = sorted({rep(primitive(d)) for d in product(range(-bound, bound+1), repeat=4) if any(d)},
                  key=lambda x:(sum(map(abs,x)),x))
    for d in rays:
        m = sum(1<<j for j,f in enumerate(faces) if good(f,d) or good(f,neg(d)))
        masks.setdefault(m,d)
    return finite_cover(masks, (1<<len(faces))-1)


def largest_clique(bad):
    pts = list(bad)
    graph = {v:set() for v in pts}
    for v,w in combinations(pts,2):
        a, b = bad[v], bad[w]
        if a & b and a & frozenset(map(neg, b)):
            graph[v].add(w)
            graph[w].add(v)
    best = []
    def visit(clique, candidates):
        nonlocal best
        if len(clique) > len(best):
            best = clique
        while len(clique) + len(candidates) > len(best):
            v, *candidates = candidates
            visit(clique+[v], [w for w in candidates if w in graph[v]])
    visit([], pts)
    return best
