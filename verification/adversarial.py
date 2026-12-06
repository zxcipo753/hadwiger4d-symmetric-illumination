"""Exact tests of all exterior pairs on a deterministic collection of rational bodies."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product
from random import Random
from instances import slabs, three_bodies
from polar4 import (active_faces, affine, axes, clipped_vertices, cross, dot,
                    good, hrep, hom, neg, polar_max_frames, rep, signs)
from edge_mergers import EDGES, intersect4
from example import rows as obstruction_rows
from family import inputs
from reflected import certify as reflected_rows

def directions():
    rays=set()
    for pattern in ((1,1,1,1),(2,2,1,1),(1,1,1,0),(3,3,1,2),(4,3,2,1)):
        for p in set(permutations(pattern)):
            for s in signs:
                rays.add(rep(tuple(v*a for v,a in zip(s,p))))
    return sorted(rays,key=lambda v:(sum(map(abs,v)),v))

def exterior(rowlist,b):
    k=b.index(0)
    lo,hi=F(-1),F(1)
    for q in rowlist:
        for s in (-1,1):
            a=s*q[k]
            rhs=q[4]-s*dot(q[:4],b)
            if a>0:hi=min(hi,F(rhs,a))
            elif a<0:lo=max(lo,F(rhs,a))
            elif rhs<0:return True
    return lo>hi

def noncorner_faces(rows):
    vertices=clipped_vertices(rows)
    active=active_faces(vertices,rows)
    faces=set()
    corners=[]
    for v,f in active.items():
        if all(abs(a)==v[4] for a in v[:4]):
            corners.extend((f,frozenset(map(neg,f))))
        else:
            faces.add(f)
    # Every proper face either contains a noncorner vertex or two cube vertices.
    # The minimal face containing two corners has the common active rows.
    for a,b in combinations(corners,2):
        f=a&b
        if f:faces.add(f)
    return list(faces)

def exact_line(faces):
    if not faces:return (1,1,1,1)
    for rest in product((-1,1),repeat=len(faces)-1):
        constraints=sorted(set().union(*(f if s>0 else set(map(neg,f))
                                         for f,s in zip(faces,(1,)+rest))))
        if any(neg(q) in constraints for q in constraints):continue
        # Set redundant unknowns to zero by choosing independent columns of the
        # full coefficient matrix. The remaining nonempty feasible region is
        # pointed, and hence has a vertex. Enumerate all such choices at once.
        for rank in range(1,min(4,len(constraints))+1):
            for active in combinations(constraints,rank):
                for zero in combinations(axes,4-rank):
                    p=intersect4(tuple(q+(1,) for q in active)+tuple(e+(0,) for e in zero))
                    if p and all(dot(q,p[:4])>=p[4] for q in constraints):
                        return p[:4]
    return None

def test(rows,library):
    assert polar_max_frames(rows)[0]==1
    norm=max(sum(map(abs,affine(q))) for q in rows)
    edges=sorted({rep(b) for b in EDGES})
    ext=[b for b in edges if exterior(rows,b)]
    faces=noncorner_faces(rows)
    mask=lambda b:sum(1<<i for i,f in enumerate(faces) if good(f,b) or good(f,neg(b)))
    masks={b:mask(b) for b in edges}
    assert (1<<len(faces))-1==__import__('functools').reduce(int.__or__,masks.values())
    full=(1<<len(faces))-1
    found=0
    cache={0:True}
    for a,b in combinations(ext,2):
        covered=0
        for k,v in masks.items():
            if k not in (a,b):covered|=v
        dark=full^covered
        if dark not in cache:
            residual=[f for i,f in enumerate(faces) if dark>>i&1]
            line=next((v for v in library if all(good(f,v) or good(f,neg(v)) for f in residual)),None)
            if line is None:line=exact_line(residual)
            if line is not None:
                assert all(good(f,line) or good(f,neg(line)) for f in residual)
            cache[dark]=line is not None
        found+=cache[dark]
    return norm,len(ext),len(ext)*(len(ext)-1)//2,found

def suite():
    library=directions()
    cases=[("strict",slabs(obstruction_rows())),("reflected",slabs(reflected_rows()))]
    data,_=inputs()
    for x in (F(1,100),F(1,200),F(1,1000)):
        value=lambda coeff:sum(v*x**i for i,v in enumerate(coeff))
        rows=[tuple(value(a)/value(h) for a in p) for p,h in data]
        cases.append(("parametric",slabs(rows)))
    for c in (F(17,50),F(7,20),F(3,8)):
        cases.append(("axis",slabs([(1,)+tuple(c*v for v in s) for s in product((-1,1),repeat=3)])))
    for rs in three_bodies()[:2]:
        cases.append(("earlier",rs))
    rng=Random(74239)
    seed=(F(4,5),F(7,10),F(5,16),F(5,16))
    for j in range(20):
        # Bias some slabs towards a common coordinate contact and cluster the
        # others near the diagonal. Shrink until every determinant is admissible.
        raw=[]
        owners=[tuple(rng.choice((-1,1)) for _ in range(4)) for k in range(2)]
        for k in range(4+j%5):
            s=owners[k%2]; a=k%4
            raw.append(tuple(s[i]*F(rng.randint(65,96) if i==a else rng.randint(12,70),100) for i in range(4)))
        scale=F(1)
        while True:
            rs=slabs([seed]+[tuple(scale*z for z in q) for q in raw])
            if polar_max_frames(rs)[0]==1:break
            scale*=F(9,10)
        cases.append(("clustered",rs))
    stats=Counter()
    for name,rows in cases:
        norm,ex,allpairs,success=test(rows,library)
        assert F(2)<norm<F(82,25) and success>0,(name,norm,ex,allpairs,success)
        if name=="reflected":
            assert (ex,allpairs,success)==(14,91,90)
        stats['bodies']+=1;stats['pair_choices']+=allpairs;stats['admit_a_line']+=success
        print(name,str(norm),ex,allpairs,success,flush=True)
    assert stats=={"bodies":30,"pair_choices":1781,"admit_a_line":1780}
    print("Exterior-pair audit",dict(stats))
    return stats

if __name__=="__main__":
    suite()
