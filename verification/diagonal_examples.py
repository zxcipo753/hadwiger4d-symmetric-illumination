"""Verify all finite certificates in the accompanying research note (Python 3.8+)."""
from fractions import Fraction as F
from itertools import combinations
from exact_geometry import (
    ALL_ROWS, AXES, SIGNS, antipodes, badness_margin, dot, face, inverse,
    minor_maxima, multiply, verify_whole_body, weight_interval,
)
from edge_positions import (
    E, V, verify_position_bound, verify_four_positions, independent_seven_edge_count,
)


def sign_class(x):
    return sum(1 << (3-i) for i in range(1,4) if x[i]*x[0]<0)


def show(values):
    return ', '.join(map(str, values))


def verify_c4():
    T = tuple(tuple(F(t,100) for t in r) for r in (
        (104,-6,-6,0), (-6,104,6,0), (-6,6,104,0), (-1,0,1,90)))
    inverse_transpose = tuple(zip(*inverse(T)))
    extra = tuple(tuple(t/2 for t in multiply(inverse_transpose,v)) for v in V)
    maxima = minor_maxima(extra)
    assert maxima == (F(5,9), F(7625,12789), F(12500,21609), F(625000,626661))
    vertices, classes, added = [], [], []
    for i,j,s in ((0,1,1), (0,2,1), (1,2,-1)):
        for h in (F(1,55), -F(1,55)):
            u = [0]*4
            u[i], u[j] = 1+h, s*(1-h)
            x = multiply(T,u)
            assert all(x) and sum(abs(t)==1 for t in x)==1
            active = face(extra,x)
            assert badness_margin(active) >= F(5,609)
            r = next(p for p in antipodes(extra) if dot(p,x)==1)
            axis = next(p for p in antipodes(AXES) if dot(p,x)==1)
            added.append(tuple((a+b)/F(2) for a,b in zip(axis,r)))
            vertices.append(x)
            classes.append(sign_class(x))
    assert classes == [3,1,5,0,4,3]
    counts = verify_whole_body(extra, ((2,1,1,1), (1,2,-1,1)), (30,6,2))
    print('C4: classes', sorted(set(classes)), '; minor maxima', show(maxima),
          '; vertex pairs / bad pairs / minimum extra pairs', counts)
    scale = F(10001,10000)
    modified = tuple(tuple(scale*t for t in p) for p in extra+tuple(added))
    assert max(minor_maxima(modified))<1
    for x in vertices:
        y = tuple(t/scale for t in x)
        assert all(0<abs(t)<1 for t in y)
        assert badness_margin(face(modified,y))>0
    print('C4: the six vertices also have a strict no-unit-coordinate realization.')


def gh_data():
    x = (F(999,1000), F(1), F(1,1000), F(1,500))
    y = (F(39,40), F(1,20), F(1), F(1,10))
    m = (F(5,1998), F(999,1000), -F(3,4), -F(3,8))
    n = (-F(37,780), -F(1,8), F(99,100), F(5,8))
    normals = [m,n]
    # The three given entries are hundredths, in original coordinate order.
    # Incidence determines the coordinate at the 1 of x or y.
    for point, free in (
        (x,(53,43,-58)), (x,(54,-61,59)), (x,(43,49,51)),
        (y,(54,-53,47)), (y,(45,54,-50)), (y,(49,40,55)), (y,(46,-54,-57))):
        k = point.index(1)
        row = [F(t,100) for t in free]
        row.insert(k,0)
        row[k] = 1-dot(point,row)
        normals.append(tuple(row))
    return (x,y), tuple(normals)


def verify_gh():
    points, extra = gh_data()
    maxima = minor_maxima(extra)
    assert maxima == (F(999,1000), F(3954663,4000000), F(790193079,800000000),
                      F(30941348666759,31200000000000))
    expected = ((F(62937,1250),None), (F(949,920),F(5811,185)))
    for x,interval in zip(points,expected):
        assert sum(t==1 for t in x)==1 and all(t>0 for t in x)
        active = face(extra,x)
        assert badness_margin(active)>0
        assert weight_interval(active,0,(1,1,1,1))==interval
    assert expected[0][0]>expected[1][1]>1
    counts = verify_whole_body(extra, ((2,1,1,-1),), (53,2,1))
    print('GH prime: intervals (62937/1250, infinity), (949/920, 5811/185);',
          'minor maxima', show(maxima), '; instance counts', counts)
    scale = F(10001,10000)
    modified = tuple(tuple(t*scale for t in p) for p in extra)
    assert max(minor_maxima(modified))<1
    for x, interval in zip(points,expected):
        y = tuple(t/scale for t in x)
        assert all(0<t<1 for t in y)
        active = face(modified,y)
        assert badness_margin(active)>0
        assert weight_interval(active,0,(1,1,1,1))==interval
    print('GH prime: both intervals persist with zero unit coordinates.')


def verify_sharpness():
    t = F(2,5)
    extra = tuple(tuple(t if i==k else F(1) for i in range(3))+(eps*t,)
                  for k in range(3) for eps in (-1,1))
    assert minor_maxima(extra)==(1,F(21,25),F(108,125),F(432,625))
    normals = antipodes(AXES+extra)
    for i,axis in enumerate(AXES):
        expose = tuple(1 if j==i else -F(1,10) if j<3 and i<3 else 0 for j in ALL_ROWS)
        assert dot(expose,axis)==1 and all(dot(expose,p)<1 for p in normals if p!=axis)
    bad_ids = []
    for j,e in enumerate(E):
        h = max(dot(p,e) for p in normals)
        if h==1 and badness_margin(face(extra,e))>=0:
            bad_ids.append(j)
    assert bad_ids==[0,1,5,6,8,9]
    directions = ((F(1,2),1,-1,1), (-1,F(1,2),1,1), (1,-1,F(1,2),1))
    counts = verify_whole_body(extra,directions,(24,6,3))
    print('F3e sharp example: positions',bad_ids,'; instance counts',counts)

    # A matching of four parallel edges for a frame with a nonextreme first axis.
    parallel = tuple((1,)+tuple(F(s,3) for s in v[1:]) for v in V)
    assert minor_maxima(parallel)==(1,F(2,3),F(4,9),F(16,27))
    assert all(badness_margin(face(parallel,E[j]))>=0 for j in (0,1,2,3))


if __name__ == '__main__':
    verify_c4()
    verify_gh()
    verify_position_bound()
    independent_seven_edge_count()
    verify_four_positions()
    verify_sharpness()
    print('All exact checks passed.')
