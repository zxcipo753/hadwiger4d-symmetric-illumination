"""The three diagonal examples, their natural aligned overlays, and a prism."""
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import sys


from exact_geometry import inverse, multiply
from edge_positions import V
from diagonal_examples import gh_data
from polar4 import (active_faces, affine, axes, cheap_cover, clipped_vertices, dot, hom,
                    hrep, largest_clique, polar_max_frames, rep, unlit)


def slabs(extras):
    return tuple(sorted({hrep(hom(p)) for p in tuple(axes)+tuple(extras)}))


def three_bodies():
    T = tuple(tuple(F(n,100) for n in r) for r in (
        (104,-6,-6,0),(-6,104,6,0),(-6,6,104,0),(-1,0,1,90)))
    dual = tuple(zip(*inverse(T)))
    c = slabs(tuple(tuple(x/2 for x in multiply(dual,v)) for v in V))
    g = slabs(gh_data()[1])
    t = F(2,5)
    a = slabs(tuple(tuple(t if i==k else 1 for i in range(3))+(s*t,)
                    for k in range(3) for s in (-1,1)))
    return c,g,a


def prism():
    cols = tuple(tuple(F(t,2) for t in r) for r in (
        (1,-1,1,-1),(2,0,-2,0),(2,0,0,0),(0,2,0,-2)))
    inv = inverse(tuple(zip(*cols)))
    vectors = axes + ((0,0,0,0),)
    return slabs(tuple(multiply(inv,tuple(a-b for a,b in zip(vectors[i],vectors[j])))
                       for i,j in ((0,1),(0,2),(0,3),(0,4),(1,2),(1,3),(2,3))))


def reframe(rows, vertices, ids):
    cols = tuple(affine(rows[i]) for i in ids)
    inv = inverse(tuple(zip(*cols)))
    normals = tuple(hrep(hom(multiply(inv,affine(p)))) for p in rows)
    pts = tuple(sorted({hrep(hom(multiply(cols,affine(x)))) for x in vertices}))
    return normals,pts


def examine(rows, pts):
    faces = active_faces(pts, rows)
    bad = unlit(faces)
    lower = largest_clique(bad)
    upper = cheap_cover(bad) if bad else ()
    return len(pts), len(bad), tuple(lower), upper


def main():
    c,g,a = three_bodies()
    bodies = [clipped_vertices(rows) for rows in (c,g,a)]
    for name, rows, pts in zip(('C4','GH','A6'), (c,g,a), bodies):
        print(name, examine(rows,pts), flush=True)
    for size in (2,3):
        for ids in combinations(range(3),size):
            name = ''.join('CGA'[i] for i in ids)
            rows = tuple(sorted(set.union(*(set((c,g,a)[i]) for i in ids))))
            pts = clipped_vertices(rows)
            det,frames = polar_max_frames(rows)
            print(name,'intersection; common coordinates', examine(rows,pts), flush=True)
            print('det',det,'extreme frames',len(frames),flush=True)
            for frame in frames:
                new_rows,new_pts = reframe(rows,pts,frame)
                print('frame',frame,examine(new_rows,new_pts),flush=True)
            # Dual of the convex hull equals the intersection of the polars.
            all_pts = tuple(sorted(set.union(*(set(bodies[i]) for i in ids))))
            dual_points = clipped_vertices(all_pts)
            hull_vertices = clipped_vertices(dual_points)
            print(name,'convex hull',examine(dual_points,hull_vertices),flush=True)
    rows = prism()
    print('prism',rows,examine(rows,clipped_vertices(rows)),flush=True)


if __name__ == '__main__':
    main()
