"""Exact checks for the examples in the direction note. Python 3.10+."""
from fractions import Fraction as F
from itertools import combinations, product

from half_cube import check as check_shell
from instances import (active_faces, affine, axes, cheap_cover, clipped_vertices, dot,
                       hom, largest_clique, polar_max_frames, prism, reframe,
                       slabs, three_bodies)
from polar4 import good, neg, rep, signs, unlit
from exact_geometry import vertices_and_bad_faces
from edge_positions import E


def both(rays):
    return tuple(rays)+tuple(map(neg,rays))


def exact_instance_tests():
    bodies=three_bodies()
    vertices=[clipped_vertices(rs) for rs in bodies]
    for rs,pts,(n,m,r) in zip(bodies,vertices,((30,6,2),(53,2,1),(24,6,3))):
        assert polar_max_frames(rs)[0]==1
        fs=active_faces(pts,rs)
        bad=unlit(fs)
        assert (len(fs),len(bad),len(cheap_cover(bad)))==(n,m,r)
        if len(largest_clique(bad))<r:
            # A single unconstrained ray must choose one orientation for each face.
            faces=list(bad.values())
            for tail in product((-1,1),repeat=len(faces)-1):
                constraints=set().union(*(set(f if s>0 else map(neg,f))
                    for s,f in zip((1,)+tail,faces)))
                assert any(neg(q) in constraints for q in constraints)
        unit_rows={hom(e) for e in axes}
        other=tuple(affine(p) for p in rs if p not in unit_rows)
        old_total, old_bad=vertices_and_bad_faces(other)
        assert (n,m)==(old_total,len(old_bad))
    print('C4, GH prime, A6: optimal arbitrary supplemental pairs 2, 1, 3.')
    for i,rays in enumerate((((1,-1,1,0),(1,1,-1,0)),((0,1,-1,0),))):
        assert not unlit(active_faces(vertices[i],bodies[i]),signs+both(rays))
    cfaces=unlit(active_faces(vertices[0],bodies[0]))
    for v in cfaces:
        f=[tuple(s*t for t in affine(p)) for p in bodies[0] for s in (-1,1)
           if s*dot(p[:4],v[:4])==p[4]*v[4]]
        assert all(min(dot(p,s) for p in f)<=-F(5,609) for s in signs)
    afaces=active_faces(vertices[2],bodies[2])
    abad=unlit(afaces)
    def moved(s):
        D={v[:4].index(0) for v in abad if abs(dot(v[:4],s))==3*v[4]}
        return tuple(s[i]*(9 if i in D else 10) for i in range(4))
    assert not unlit(afaces,tuple(map(moved,signs)))
    expected={(0,1):(90,2,F(18515810017055531,16353550080000000),1,65),
              (0,2):(65,2,F(102160,69629),2,38),
              (1,2):(63,0,F(7784361527,3996000000),1,57),
              (0,1,2):(84,0,F(7784361527,3996000000),1,67)}
    for ids,(n,m,det,nframes,hv) in expected.items():
        rs=tuple(sorted(set.union(*(set(bodies[i]) for i in ids))))
        vs=clipped_vertices(rs)
        maxdet,frames=polar_max_frames(rs)
        assert (maxdet,len(frames))==(det,nframes)
        assert len(vs)==n and len(unlit(active_faces(vs,rs)))==m
        for frame in frames:
            rr,vv=reframe(rs,vs,frame)
            assert not unlit(active_faces(vv,rr))
        generators=set.union(*(set(vertices[i]) for i in ids))
        dual=clipped_vertices(generators)
        hull=clipped_vertices(dual)
        assert len(hull)==hv and set(hull)<=generators and not unlit(active_faces(hull,dual))
    print('All aligned 2-body and 3-body intersections and convex hulls: r=0 in the reported frames.')
    rows=prism()
    pts=clipped_vertices(rows)
    faces=active_faces(pts,rows)
    bad=unlit(faces)
    assert polar_max_frames(rows)[0]==1 and max(sum(map(abs,affine(q))) for q in rows)==2
    assert (len(pts),len(bad),len(largest_clique(bad)),len(cheap_cover(bad)))==(14,6,6,6)
    assert all(good(f,v[:4]) for v,f in bad.items())
    dirs=[(s[0]*(10+s[0]*s[1]),10*s[1],10*s[2],10*s[3]) for s in signs]
    assert not unlit(faces,dirs)
    print('Prism: r=6, a six-clique, and all 28 vertices illuminated by 16 perturbed diagonals.')
    cap=(F(99,100),F(99,200),F(1,20),F(99,200))
    cut_prism=slabs([affine(p) for p in rows]+[cap])
    assert polar_max_frames(cut_prism)[0]==1
    assert max(sum(abs(t) for t in affine(p)) for p in cut_prism)==F(203,100)
    x=(F(1,2),-1,-1,0)
    f=active_faces([hom(x)],cut_prism)[hom(x)]
    assert [d for d in both(E) if good(f,d)]==[(1,-1,-1,0)]
    assert abs(dot(cap,x))<1
    print('Separated edge in the capped prism: its midpoint still privately lights a boundary point.')
    for rs,number in zip((*bodies,cut_prism),(2,1,7,1)):
        faces=active_faces(clipped_vertices(rs),rs)
        assert not any(all(abs(t)==x[4] for t in x[:4]) for x in faces)
        points=list(map(affine,rs))
        height=max(sum(map(abs,p)) for p in points)
        candidates=set()
        for p in points:
            for s in signs:
                if dot(p,s)!=height:
                    continue
                for j in range(4):
                    if abs(p[j])==min(map(abs,p)):
                        candidates.add(rep(s[:j]+(0,)+s[j+1:]))
        assert len(candidates)==number
        for a in candidates:
            other=both([e for e in E if e!=a])
            assert not unlit(faces,other)
    print('Maximal-height generators: 2, 1, 7, 1 separated-edge candidates; deleting any one works on its test body.')


def root_checks():
    roots=[tuple(x+s*y for x,y in zip(a,b)) for a,b in combinations(axes,2) for s in (-1,1)]
    R=((10,-1,-2,-3),(1,10,-3,2),(2,3,10,-1),(3,-2,1,10))
    assert all(dot(a,b)==(114 if i==j else 0) for i,a in enumerate(R) for j,b in enumerate(R))
    rotated=both([tuple(dot(r,p) for r in R) for p in roots])
    v=(1,1,1,1)
    cut=slabs(((F(2,7),)*4,))
    cf=active_faces(clipped_vertices(cut),cut)
    b=unlit(cf,both(roots))
    corners=[x for x in b if tuple(abs(z) for z in x[:4])==(x[4],)*4]
    assert len(corners)==7 and not unlit(cf,both([x[:4] for x in corners]))
    for e in E:
        assert all(abs(dot(affine(p),e))<=1 for p in cut)
        normals=[tuple(s*t for t in p[:4]) for p in cut for s in (-1,1) if s*dot(p[:4],e)==p[4]]
        assert [q for q in both(E) if good(normals,q)]==[e]
    for rs in (slabs(()),cut,*three_bodies(),prism()):
        assert not unlit(active_faces(clipped_vertices(rs),rs),rotated)
    # An exact max-det body where that same rotation strictly misses the cube vertex v.
    extra=[]
    for d in rotated[:12]:
        n,h=dot(d,d),dot(d,v)
        assert n==228 and h*h<=676
        p=tuple(F(n*t-h*c,4*n-h*h) for t,c in zip(v,d))
        side=tuple(c-F(h*t,4) for t,c in zip(v,d))
        for s in (-1,1):
            q=tuple(t+F(s,1000)*y for t,y in zip(p,side))
            assert dot(q,v)==1 and dot(q,q)<1 and s*dot(q,d)>0
            extra.append(q)
    assert all(abs(dot(p,v))<=1 for p in extra)
    print('D4: cut cube needs 7 pairs, rotation covers all six test bodies; a seventh body strictly blocks that rotation.')


if __name__=='__main__':
    check_shell()
    exact_instance_tests()
    root_checks()
    print('All direction certificates passed.')
