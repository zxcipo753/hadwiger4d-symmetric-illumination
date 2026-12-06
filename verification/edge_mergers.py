"""Independent, exact checks for the merger theorems. Run with python -B verify_all.py.
The input data, proof of the parameter family and merger certificate are local.
Integer maximal cofactors enumerate the sliced dual polytopes and primal cells.
"""
import json
from fractions import Fraction as F
from functools import lru_cache, reduce
from itertools import combinations, permutations, product
from math import gcd, lcm, prod
from pathlib import Path
from example import P, POINTS, rows as example_rows

HERE = Path(__file__).resolve().parent
AXES = tuple(tuple(int(i == j) for i in range(4)) for j in range(4))
SIGNS = tuple(product((-1, 1), repeat=4))
EDGES = tuple(b for b in product((-1, 0, 1), repeat=4) if b.count(0) == 1)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def neg(a):
    return tuple(-x for x in a)


def rep(a):
    return max(a, neg(a))


def introw(row):
    denominator = lcm(*(F(x).denominator for x in row))
    values = tuple(int(x*denominator) for x in row)
    divisor = reduce(gcd, values, 0) or 1
    return tuple(x//divisor for x in values)


def det3(a, b, c):
    return (a[0]*(b[1]*c[2]-b[2]*c[1]) - a[1]*(b[0]*c[2]-b[2]*c[0])
            + a[2]*(b[0]*c[1]-b[1]*c[0]))


def cross4(a, b, c):
    return tuple((-1)**j * det3(*(u[:j]+u[j+1:] for u in (a,b,c))) for j in range(4))


def meets(rows, point):
    return all(dot(r[:-1],point[:-1]) <= r[-1]*point[-1] for r in rows)


def normalize(v):
    if not v[-1]:
        return None
    k = reduce(gcd, v, 0) * (1 if v[-1]>0 else -1)
    return tuple(x//k for x in v)


def polytope():
    generators = example_rows()
    assert len(generators) == 17
    assert all(max(map(abs,q)) < 1 for q in generators[4:])
    norm = lambda q: sum(map(abs,q))
    assert norm(P) == F(17,8) and max(map(norm,generators[5:])) == F(3787000,1797293)
    assert [i for i,c in enumerate(P) if norm(P)-2*c>1] == [2,3]
    slabs = [introw(q+(1,)) for q in generators]
    vertices = set()
    frames = []
    next_volume = F(0)
    for ids in combinations(range(len(slabs)),4):
        mat = [slabs[j][:-1] for j in ids]
        den = [slabs[j][-1] for j in ids]
        cof = [tuple((-1)**i*v for v in cross4(*(mat[:i]+mat[i+1:]))) for i in range(4)]
        volume = dot(mat[0],cof[0])
        ratio = F(abs(volume),prod(den))
        if ratio == 1:
            frames.append(ids)
        elif ratio < 1:
            next_volume = max(next_volume,ratio)
        else:
            raise AssertionError((ids,ratio))
        if not volume:
            continue
        for signs in product((-1,1), repeat=3):
            rhs = [a*b for a,b in zip((1,)+signs,den)]
            nums = tuple(dot(rhs,col) for col in zip(*cof))
            if all(abs(dot(r[:-1],nums)) <= r[-1]*abs(volume) for r in slabs):
                vertices.add(rep(tuple(F(v,volume) for v in nums)))
    assert frames == [(0,1,2,3)]
    assert next_volume == F(1606680000000,1616645283277)
    assert len(vertices) == 59
    oriented_rows = [v for q in generators for v in (q,neg(q))]
    faces = {v:[q for q in oriented_rows if dot(q,v)==1] for v in vertices}
    A4,A3 = (1,1,1,0),(1,1,0,1)
    for x,a,margin in zip(POINTS,(A4,A3),(F(-9000,1801889),F(-1800,360113))):
        assert x in vertices and len(faces[x])==7
        assert all(abs(dot(q,x))<=1 for q in generators)
        scores = {b:min(dot(q,b) for q in faces[x]) for b in EDGES}
        assert scores[a] == 1 and max(scores[b] for b in EDGES if b not in (a,neg(a)))==margin
        assert scores[neg(a)]<0 and margin + F(17,8*500)<0

    # The four concrete cross-minors mentioned in the question. Intersect segments
    # of owner-face vertices with the two adjacent rival hyperplanes.
    paired_rows=[]
    for owner,(h,i,d) in enumerate(((2,0,3),(3,1,2))):
        local=generators[5+6*owner:11+6*owner]
        witnesses=[]
        for shift,sign in enumerate((1,-1)):
            b=tuple(int(k in (h,i))-sign*int(k==d) for k in range(4))
            v,w=local[shift],local[shift+2]
            a,c=dot(v,b),dot(w,b)
            assert a*c<0
            q=tuple((a*y-c*x)/(a-c) for x,y in zip(v,w))
            assert dot(q,POINTS[owner])==1 and dot(q,b)==0 and sign*q[d]>0
            assert abs(dot(q,POINTS[1-owner]))<1
            witnesses.append(q)
        paired_rows.append(witnesses)
    minors=[u[2]*v[3]-u[3]*v[2] for u,v in product(*paired_rows)]
    assert minors==[F(9679500000,1617815347741),F(4839750000,5065037137),
                    F(38718000000,40398159347),F(0)]
    assert max(minors)<F(24,25)
    assert [dot(P,z) for z in POINTS]==[F(79029,80000),F(78967,80000)]

    cache = {}
    def lit(b):
        if b not in cache:
            cache[b] = {v for v,face in faces.items() if all(dot(q,b)>0 for q in face)}
        return cache[b]
    def dark(dirs):
        return vertices.difference(*(lit(d) for d in dirs))
    def omit(ds, *bs):
        return [v for v in ds if rep(v) not in {rep(b) for b in bs}]
    def replace(ds, a, b):
        assert a in ds and neg(a) in ds
        return omit(ds,a)+[b,neg(b)]
    def exterior(b):
        k=b.index(0)
        lo,hi=F(-1),F(1)
        for q in oriented_rows:
            s=1-dot(q,b)
            if q[k]>0:
                hi=min(hi,s/q[k])
            elif q[k]<0:
                lo=max(lo,s/q[k])
            elif s<0:
                return True
        return lo>hi
    ext=[b for b in EDGES if b==rep(b) and exterior(b)]
    corners={x for x in vertices if all(abs(t)==1 for t in x)}
    assert corners=={(1,1,-1,-1)} and len(ext)==12
    deletable=[b for b in ext if dark(omit(EDGES,b))==corners]
    assert len(deletable)==10 and set(ext)-set(deletable)=={A3,A4}
    old,tilt=(0,1,-1,-1),(F(1,2),1,-1,-1)
    assert not dark(replace(omit(EDGES,(0,1,1,1)),old,tilt))
    for b in ((1,1,1,1),(2,2,1,1)):
        family=replace(omit(EDGES,A3,A4)+[b,neg(b)],old,tilt)
        assert len(set(family))==30 and not dark(family)
    cuts=[]
    for k in (1,2):
        for S in combinations(range(5),k):
            b=tuple(F(5*(i in S)-k,P[i]) for i in range(4))
            cuts.extend((b,neg(b)))
    assert len(set(cuts))==30 and not dark(cuts)
    assert not dark(SIGNS)
    # Evaluate only rays lighting this vertex. Other rays cannot give a positive margin.
    margin=F(1)
    for v in vertices:
        deepest=F(0)
        for b in SIGNS:
            if v not in lit(b):
                continue
            steps=[(dot(q,v),dot(q,b)) for q in generators]
            for k in range(8):
                t=F(1,2**k)
                deepest=max(deepest,1-max(abs(a-t*c) for a,c in steps))
        margin=min(margin,deepest)
    assert margin==F(406750,1800253) and margin/(10-margin)>F(1,50)
    print("Polytope: 2,380 four-row sets, unique signed coordinate frame, 59 vertex pairs;")
    print("  both maximal-normal candidates strictly exclusive, 10 other deletions, 16 diagonals.")
    print("  Product-neighbourhood margin =",margin)


def family_neighbourhood():
    from family import check
    rows=check()
    assert len(rows)==11
    slabs=[introw(w+(1,)) for q in rows for w in (q,neg(q))]
    projective=primal_vertices(slabs)
    vertices={rep(tuple(F(z,x[-1]) for z in x[:4])) for x in projective}
    assert len(vertices)==30
    margin=F(1)
    for x in vertices:
        values=[dot(q,x) for q in rows]
        deepest=F(0)
        for b in SIGNS:
            changes=[dot(q,b) for q in rows]
            for k in range(5):
                t=F(1,2**k)
                deepest=max(deepest,1-max(abs(a-t*v) for a,v in zip(values,changes)))
        margin=min(margin,deepest)
    assert margin==F(1,4) and F(1,44)<margin/(10-margin)==F(1,39)
    print("Parametric family: 16 fixed diagonals; limiting body has 30 vertex pairs and margin 1/4.")


def upper_endpoint(target, strengthened=False):
    """Cover six tetrahedra using rational root bracketing on a fixed dyadic grid."""
    categories={"merger":0,"quadratic":0,"two minors":0}
    deepest=0
    def cell_ok(T):
        u,v,w,g=(min(p[i] for p in T) for i in range(4))
        if g>=F(29,40):
            assert 5*g*g-5*g+1>=0 and g>F(1,2)
            return "merger"
        if strengthened:
            m=min(sorted(p)[2] for p in T)
            if g>=F(71,100) or (g>=F(7,10) and m>=F(3,4)):
                return "merger"
            if 3*g>2 and m*(2*g-1)>=(1-g)*(3*g-1):
                return "merger"
        c=max((1-a)/(b+d-s) for a,b,d,s in T)
        assert 0<=c<1 and min(u,v,w)>=F(16,25)
        low=(1-F(3,2)*c)/(1-c)
        if low<=0 or 2*low**2<=1:
            return None
        Q=lambda x:(u+v)*x*x-x-u/2
        assert 2*(u+v)*low>1
        if Q(low)>0:
            return "quadratic"
        if Q(1)<=0:
            return None
        # The positive quadratic root lies between low and high throughout.
        left,right=low,F(1)
        for _ in range(18):
            mid=(left+right)/2
            if Q(mid)<0:
                left=mid
            else:
                right=mid
        assert Q(right)>=0
        if right>=1:
            return None
        def bound(x):
            s=1/(2*x)
            return (1-c)*x+c*(s+(1+w*(s-x))/v)
        return "two minors" if max(bound(low),bound(right))<1 else None
    def visit(T, level):
        nonlocal deepest
        deepest=max(deepest,level)
        proof=cell_ok(T)
        if proof:
            categories[proof]+=1
            return
        assert level<26, T
        # Exact midpoint subdivision. Tie breaking uses the first pair in lexicographic order.
        i,j=max(combinations(range(4),2), key=lambda ab:
                sum(abs(a-b) for a,b in zip(T[ab[0]],T[ab[1]])))
        middle=tuple((a+b)/2 for a,b in zip(T[i],T[j]))
        for k in (i,j):
            U=T.copy()
            U[k]=middle
            visit(U,level+1)
    for order in permutations(range(3)):
        # g is the smallest coordinate, the other three have the chosen increasing order.
        simplex=[]
        for h in range(4):
            ids=(3,)+order[:h]
            simplex.append(tuple(1-(4-target)/len(ids) if i in ids else F(1) for i in range(4)))
        assert all(sum(v)==target and min(v)==v[3] for v in simplex)
        visit(simplex,0)
    print("Uniform upper endpoint",target,";",categories,"; maximum depth",deepest)


def golden_threshold():
    # t=(3-sqrt(5))/2 is defined by t^2-3t+1=0.
    poly=lambda x:x*x-3*x+1
    assert poly(F(3,8))>0>poly(F(2,5))
    assert (1+F(2,5))**2<2
    assert 5*F(29,40)**2-5*F(29,40)+1>0
    print("Golden-ratio merger threshold: exact signs and quadratic reduction.")


@lru_cache(maxsize=4096)
def normal_vertices(r,cap,b,weights=None):
    """Generate all extreme one-row obstructions. Solve the equality and every triple
    of active original inequalities in integer homogeneous coordinates (no clipping).
    """
    constraints=[]
    for a in AXES:
        constraints.extend([introw(a+(1,)),introw(neg(a)+(1,))])
    constraints.extend(introw(s+(cap,)) for s in SIGNS)
    weight=weights or (r,)*4
    for i,j in permutations(range(4),2):
        direction=tuple(weight[j]*a-weight[i]*c for a,c in zip(AXES[i],AXES[j]))
        constraints.append(introw(direction+(1,)))
    k=next(i for i,v in enumerate(b) if v)
    ids=tuple(i for i in range(4) if i!=k)
    # project away q_k using b.q=0, in three free coordinates.
    inequalities=list(dict.fromkeys(introw(tuple(F(n[i])-F(n[k])*b[i]/b[k] for i in ids)+(n[-1],))
                                   for n in constraints))
    candidates=set()
    for tri in combinations(inequalities,3):
        hom=tuple(row[:3]+(-row[-1],) for row in tri)
        pt=normalize(cross4(*hom))
        if pt is None or not meets(inequalities,pt):
            continue
        q=[F(0)]*4
        for i,t in zip(ids,pt):
            q[i]=F(t,pt[-1])
        q[k]=-dot(q,b)/b[k]
        # Rearrangement over equal direction entries is valid in the ordered primal chamber.
        if any(b[i]==b[j] and weight[i]==weight[j] and q[i]<q[j] for i,j in combinations(range(4),2)):
            continue
        assert dot(q,b)==0 and max(map(abs,q))<=1 and sum(map(abs,q))<=cap and max(q)-min(q)<=1/r
        candidates.add(introw(tuple(-a for a in q)+(-1,)))
    assert candidates
    return candidates


def null5(rows):
    """An integer null vector of four five-coordinate row vectors."""
    a,b,c,d=rows
    minors=[]
    for j in range(5):
        x,y,z,t=[s[:j]+s[j+1:] for s in (a,b,c,d)]
        minors.append((-1)**j*dot(x,cross4(y,z,t)))
    return normalize(minors)


def intersect4(hyperplanes):
    return null5(tuple(a[:4]+(-a[-1],) for a in hyperplanes))


def primal_vertices(rows):
    points=set()
    for active in combinations(rows,4):
        pt=intersect4(active)
        if pt and meets(rows,pt):
            points.add(pt)
    return points


def cut_vertices(rows, points, plane):
    """New vertices have three independent old active planes and the cutting plane.
    This implementation does not rely on an adjacency test or on the discovery script.
    """
    kept={v for v in points if meets([plane],v)}
    if not kept or len(kept)==len(points):
        return kept
    if not any(dot(plane[:4],v[:4])<plane[-1]*v[-1] for v in kept):
        return kept
    for support in combinations(rows,3):
        pt=intersect4(support+(plane,))
        if pt and meets(rows,pt):
            kept.add(pt)
    return kept


def paired_certificate(cert):
    r,cap,tau=map(F,cert["parameters"])
    assert F(1,2)<r<=1 and tau>0 and cap>=4*r
    counts=[]
    for e,tree in enumerate(cert["chambers"]):
        extra=(-1,0,-1,1,-1) if e!=2 else (-1,-1,0,1,-1)
        base=[(1,0,0,0,1),(-1,1,0,0,0),(0,-1,1,0,0),
              (0,0,-1,1,0),(0,0,-1,-1,0),introw((r,r,r,r,1)),(-1,0,-1,-1,-1),extra]
        strict=[(-1,0,-1,-1,-1),extra,(0,0,-1,-1,0),(0,0,-1,0,0)]
        def inhabited(pts):
            return all(any(dot(h[:4],v[:4])<h[-1]*v[-1] for v in pts) for h in strict)
        count=0
        def replay(node,rows,points):
            nonlocal count
            count+=1
            b=tuple(map(F,node["ray"]))
            target=tuple(tau if i in (e,3) else 1 for i in range(4))
            assert b==target or (all(t in (-1,0,1) for t in b) and b.count(0)==1 and
                                  (min(b)<0<max(b) or (min(b)==0 and b.index(0) not in (3,e))))
            children={tuple(row):child for row,child in node["children"]}
            assert len(children)==len(node["children"])
            used=set()
            for form in normal_vertices(r,cap,b):
                vertices=cut_vertices(rows,points,form)
                if inhabited(vertices):
                    if form in children:
                        used.add(form)
                        replay(children[form],rows+[form],vertices)
                    else:
                        # This entire branch may be contained in a listed child.
                        assert any(all(meets([h],v) for v in vertices) for h in children),(e,b,form)
            assert used==children.keys()
        replay(tree,base,primal_vertices(base))
        counts.append(count)
    assert len(counts)==3
    print("Two-edge merger: r =",r,"L <=",cap,"tau =",tau,"; proof nodes",counts)


def weighted_certificate():
    r,m,tau=F(7,10),F(3,4),F(3,4)
    counts=[]
    for e in range(3):
        base=((1,0,0,0,1),(-1,1,0,0,0),(0,-1,1,0,0),(0,0,-1,1,0),
              (0,0,-1,-1,0),(-1,0,-1,-1,-1))
        extra=(-1,0,-1,1,-1) if e!=2 else (-1,-1,0,1,-1)
        strict=[base[-1],extra,(0,0,-1,-1,0),(0,0,-1,0,0)]
        weights=tuple(r if i in (e,3) else m for i in range(4))
        ray=tuple(tau if i in (e,3) else F(1) for i in range(4))
        forms=normal_vertices(r,F(4),ray,weights)
        sizes=[]
        for sign in (-1,1):
            coefficients=weights[:3]+((m if sign<0 else r),)
            rows=list(base)+[extra,(0,0,0,-sign,0),introw(coefficients+(1,))]
            points=primal_vertices(rows)
            for form in forms:
                branch=cut_vertices(rows,points,form)
                assert any(all(dot(h[:4],v[:4])>=h[4]*v[4] for v in branch) for h in strict)
            sizes.append(len(points))
        counts.append((len(forms),sizes))
    print("Weighted merger, r=7/10 and second largest >=3/4:",counts)


if __name__ == "__main__":
    polytope()
    family_neighbourhood()
    golden_threshold()
    certs=json.loads((HERE/"merger_certificate.json").read_text())
    for cert in certs:
        paired_certificate(cert)
    assert any(tuple(map(F,c["parameters"]))==(F(71,100),F(4),F(3,4)) for c in certs)
    weighted_certificate()
    upper_endpoint(F(53,16))
    upper_endpoint(F(82,25),strengthened=True)
