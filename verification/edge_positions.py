"""Exact two-variable witness polygons for antipodal F3e positions."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, permutations, product

from exact_geometry import ALL_ROWS, AXES, SIGNS, antipodes, dot, minor


def representative(v):
    return max(v, tuple(-x for x in v))


V = sorted({representative(v) for v in SIGNS})
E = sorted({representative(v[:d]+(0,)+v[d+1:]) for v in V for d in ALL_ROWS})
ENDS = [tuple(i for i, v in enumerate(V) if abs(dot(v, e)) == 3) for e in E]
ACTIONS = {
    tuple(E.index(representative(tuple(s[i]*e[p[i]] for i in ALL_ROWS))) for e in E)
    for s in V for p in permutations(ALL_ROWS)
}


def orbits(k):
    unprocessed = set(combinations(range(len(E)), k))
    while unprocessed:
        es = min(unprocessed)
        orbit = {tuple(sorted(action[j] for j in es)) for action in ACTIONS}
        unprocessed.difference_update(orbit)
        yield es, len(orbit)


@lru_cache(None)
def polygon(v, es):
    """Vertices of D_v. A segment and a singleton are allowed."""
    sign = V[v]
    first = next(e for e in es if v in ENDS[e])
    d = E[first].index(0)
    i, j, k = [t for t in ALL_ROWS if t != d]
    # For u = sign * p, write u_d = 1 and u_k = 1-u_i-u_j.
    inequalities = set()
    for b in antipodes(AXES + tuple(E[e] for e in es)):
        h = tuple(s*t for s, t in zip(sign, b))
        A, B, C = h[i]-h[k], h[j]-h[k], 1-h[d]-h[k]
        if A == B == 0:
            if C < 0:
                return ()
        else:
            inequalities.add((A, B, C))
    vertices = set()
    for (a,b,c), (f,g,h) in combinations(inequalities, 2):
        det = a*g-b*f
        if not det:
            continue
        x, y = F(c*g-b*h, det), F(a*h-c*f, det)
        if any(A*x+B*y > C for A,B,C in inequalities):
            continue
        u = [0]*4
        u[d], u[i], u[j], u[k] = 1, x, y, 1-x-y
        vertices.add(tuple(s*t for s,t in zip(sign, u)))
    return tuple(sorted(vertices))


def exclusion(es):
    degree = [sum(v in ENDS[e] for e in es) for v in range(8)]
    domains = {v: polygon(v, es) for v in range(8) if degree[v]}
    if not all(domains.values()):
        return 'empty'
    for rank in (2,3,4):
        for ids in combinations(domains, rank):
            for rows in combinations(ALL_ROWS, rank):
                vals = [minor(ps,rows) for ps in product(*(domains[v] for v in ids))]
                if min(vals)>1 or max(vals)<-1:
                    return 'minor'+str(rank)
    if max(degree) >= 3:
        return 'degree'
    return 'survives'


def covered_near_one(es, v, axis):
    """Edges certainly covered by increasing the indicated coefficient of V[v]."""
    result = set()
    s = V[v]
    for e in es:
        if v not in ENDS[e]:
            continue
        d = E[e].index(0)
        other = s[:d]+(-s[d],)+s[d+1:]
        u = V.index(representative(other))
        # p from this representative must be reoriented to the actual cube endpoint.
        if all(s[axis]*other[0]*p[axis] > 0 for p in polygon(u, es)):
            result.add(e)
    return result


def verify_position_bound():
    expected = {
        5: {'empty':16, 'minor2':16, 'minor4':1, 'degree':1, 'survives':1},
        6: {'empty':48, 'minor2':15, 'minor4':1, 'survives':1},
        7: {'empty':75, 'minor2':7},
    }
    representatives = {5:(0,1,5,6,8), 6:(0,1,5,6,8,9)}
    assert len(V)==8 and len(E)==16 and len(ACTIONS)==192
    for k, total in ((5,4368), (6,8008), (7,11440)):
        counts = Counter()
        covered = 0
        for es, size in orbits(k):
            tag = exclusion(es)
            counts[tag] += 1
            covered += size
            if tag == 'survives':
                assert es == representatives[k]
                chosen = ((0,0), (3,1), (5,2))
                assert set.union(*(covered_near_one(es,v,a) for v,a in chosen))==set(es)
        assert covered == total and counts == expected[k]
        print('F3e:', k, 'positions,', total, 'subsets,', dict(sorted(counts.items())))


def incompatible_literals(es):
    """Necessary sparse polar generators if every incident pair fails both upward tilts."""
    forced, alternatives = set(), []
    for v, sign in enumerate(V):
        dirs = [E[e].index(0) for e in es if v in ENDS[e]]
        if len(dirs) < 2:
            continue
        assert len(dirs)==2
        forced.add(representative(tuple(sign[j] if j in dirs else 0 for j in ALL_ROWS)))
        for b in (i for i in ALL_ROWS if i not in dirs):
            alternatives.append([representative(tuple(sign[b] if j==b else
                                                   -sign[k] if j==k else 0 for j in ALL_ROWS))
                                 for k in dirs])
    result = set()
    for choices in product(*alternatives):
        literals = tuple(sorted(forced | set(choices)))
        if any(abs(dot(p,E[e]))>1 for p in literals for e in es):
            continue
        if any(abs(minor(ps,rows))>1 for r in (2,3,4)
               for ps in combinations(literals,r) for rows in combinations(ALL_ROWS,r)):
            continue
        result.add(literals)
    return result


def verify_four_positions():
    surviving_matchings = set()
    special = (0,1,2,4)
    special_lits = ((1,0,0,1), (1,0,1,0), (1,1,0,0))
    counts = Counter()
    for es, size in orbits(4):
        tag = exclusion(es)
        counts[tag] += 1
        if tag != 'survives':
            continue
        if max(sum(v in ENDS[e] for e in es) for v in range(8)) == 1:
            surviving_matchings.add(es)
            continue
        lists = incompatible_literals(es)
        if es == special:
            assert lists == {special_lits}
            assert all(abs(minor(special_lits+(p,),ALL_ROWS))==2 for p in polygon(0,es))
        else:
            assert not lists
    assert counts=={'minor2':9,'survives':8,'empty':4,'degree':1}
    assert surviving_matchings=={(0,1,2,3),(0,1,4,15)}
    print('Four-position case: six nonmatching candidates admit a shared one-axis tilt;')
    print('the two remaining matching types force a nonextreme frame vector (see proof).')


def independent_seven_edge_count():
    """A second upper-bound check using only degree and signs on the 11,440 edge sets."""
    residual = []
    counts = Counter()
    for es in combinations(range(16), 7):
        dirs = [[E[e].index(0) for e in es if v in ENDS[e]] for v in range(8)]
        if any(len(pair)>=3 for pair in dirs):
            counts['degree'] += 1
            continue
        required = {}
        for v, pair in enumerate(dirs):
            if len(pair)==2:
                i,j = sorted(pair)
                required.setdefault((i,j),set()).add(V[v][i]*V[v][j])
        if any(len(signs)>1 for signs in required.values()):
            counts['opposite'] += 1
        else:
            residual.append(es)
    example = (0,1,4,10,11,13,14)
    orbit = {tuple(sorted(g[i] for i in example)) for g in ACTIONS}
    assert counts == {'degree':10624,'opposite':800}
    assert len(residual)==16 and set(residual)==orbit
    assert V[2]==(1,-1,1,-1) and E[4]==(1,-1,-1,0) and E[11]==(1,0,1,1)
    assert {E[e].index(0) for e in example if 2 in ENDS[e]}=={0,1}
    assert not polygon(2,example)
    print('Independent seven-edge count: 10624 high-degree, 800 opposite signs, 16 in one impossible orbit.')
