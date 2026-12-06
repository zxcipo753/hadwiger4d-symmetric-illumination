"""Exact polyhedral disjunctions for several replacement lines in a polar norm band."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache, reduce
from itertools import combinations, permutations, product
from math import gcd
from pathlib import Path
import json
import sys

from edge_mergers import AXES, EDGES, cross4, introw, primal_vertices
from tuned import single

def dot4(a,b):
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]+a[3]*b[3]

def value(a,x):
    return dot4(a,x)-a[4]*x[4]

def primitive(row):
    factor=reduce(gcd,row,0)
    return tuple(v//factor for v in row)

def interpolate(u,v,s,t):
    return primitive(tuple(s*b-t*a for a,b in zip(u,v)))

@lru_cache(4096)
def rank_three(rows):
    return any(any(cross4(*(r[:4] for r in rs))) for rs in combinations(rows,3))

def clip(rows, points, plane):
    positive=[]; negative=[]; kept={}
    for v,active in points.items():
        s=value(plane,v)
        if s>0:
            positive.append((v,active,s))
        else:
            kept[v]=active if s else active|{plane}
            if s<0:negative.append((v,active,s))
    for u,au,s in positive:
        for v,av,t in negative:
            shared=au&av
            if len(shared)>=3 and rank_three(tuple(sorted(shared))):
                kept[interpolate(u,v,s,t)]=shared|{plane}
    return kept

def inequalities(lo,cap):
    rows=[tuple(int(i==j)*s for j in range(4))+(1,) for i in range(4) for s in (-1,1)]
    rows.extend(introw(tuple(lo[j]*int(k==i)-lo[i]*int(k==j) for k in range(4))+(1,))
                for i,j in permutations(range(4),2))
    rows.extend(introw(s+(cap,)) for s in product((-1,1),repeat=4))
    return list(dict.fromkeys(rows))

class PolarSection:
    def __init__(self,lo,cap,extra=()):
        rows=inequalities(lo,cap)+list(extra)
        points={v+(1,):frozenset(r for r in rows[:8] if dot4(r,v)==1)
                for v in product((-1,1),repeat=4)}
        for plane in rows[8:]:
            points=clip(None,points,plane)
        self.vertices=tuple(points)
        self.edges=[(a,b) for a,b in combinations(points,2)
                    if len(points[a]&points[b])>=3 and rank_three(tuple(sorted(points[a]&points[b])))]
        self.cache={}

    def section(self,b):
        if b not in self.cache:
            score={x:dot4(x,b) for x in self.vertices}
            vs={x for x,t in score.items() if t==0}
            for x,y in self.edges:
                s,t=score[x],score[y]
                if s*t<0:
                    vs.add(interpolate(x,y,s,t) if s>0 else interpolate(y,x,t,s))
            assert vs and all(dot4(q,b)==0 and q[-1]>0 for q in vs)
            self.cache[b]=tuple(sorted(vs))
        return self.cache[b]

def diagonal_cone(rays):
    # At x=(1,B,B,B) every active row has sum at least one.
    return any(t>sum(abs(z-t) for z in b) for b in rays for t in b if t>0)

def enforce(cell,deleted):
    total=sum(cell[0])
    # A separate positive square centre can lose both alternatives only if each
    # complementary coefficient indexes a deletion.
    assert all(total-2*row[i]>1 for row in cell for i in deleted)
    assert all(min(row[i]+row[j] for row in cell)>1 for i,j in combinations(range(4),2)
               if set(range(4))-{i,j}<=set(deleted))

def chamber(cell,deleted,order,axis_covered=False):
    h,i,j,d=order
    total=sum(cell[0]); a=min(p[h] for p in cell); t=min(p[h]+p[i] for p in cell); g=max(p[d] for p in cell)
    strict=[(0,0,-1,-1,0),(-1,0,-1,-1,-1),(0,0,-1,0,0)]
    weak=[]
    if len(deleted)<4:
        retained_cut=(-1,0,-1,1,-1) if j not in deleted else (-1,-1,0,1,-1)
        # When only h can be omitted, x=(1,B,B,B) reaches e_h at equality.
        if i in deleted and j in deleted and not axis_covered:
            weak.append(retained_cut)
        else:
            strict.append(retained_cut)
    rows=[(1,0,0,0,1),(-1,1,0,0,0),(0,-1,1,0,0),(0,0,-1,1,0),
          introw((a,t-a,total-g-t,g,1)),*strict,*weak]
    points={x:frozenset(r for r in rows if value(r,x)==0) for x in primal_vertices(rows)}
    return points,strict

def inhabited(points,strict):
    return bool(points) and all(any(value(r,x)<0 for x in points) for r in strict)

def no_blockers(points,strict,groups,stats,depth=0):
    if not inhabited(points,strict):
        return True
    branches=[]
    for group in groups:
        keep=[]
        for q in group:
            vals=[value(q,x) for x in points]
            largest=max(vals)
            if largest>0 or (largest==0 and inhabited(
                    [x for x,v in zip(points,vals) if v==0],strict)):
                keep.append(q)
        if not keep:return True
        branches.append(keep)
    if not branches:return False
    stats['branch_nodes']+=1
    stats['max_depth']=max(stats['max_depth'],depth+1)
    key=min(range(len(branches)),key=lambda k:len(branches[k]))
    group=branches.pop(key)
    children={}
    # Same clipped polyhedron only needs to be checked once. The stored active
    # hyperplanes include all facets of that polyhedron.
    for q in group:
        plane=tuple(-v for v in q)
        child=clip(None,points,plane)
        if inhabited(child,strict):children.setdefault(frozenset(child),child)
    for child in children.values():
        if not no_blockers(child,strict,branches,stats,depth+1):return False
    return True

def multi(cell,cap,deleted,rays,stats):
    deleted=tuple(deleted); rays=[tuple(r) for r in rays]
    assert len(set(deleted))==len(deleted) and set(deleted)<=set(range(4))
    assert 2<=len(deleted)<=4 and len(rays)<=len(deleted)-1
    assert all(len(r)==4 and all(isinstance(x,int) for x in r) and any(r) for r in rays)
    enforce(cell,deleted)
    lo=tuple(max(F(0),min(p[i] for p in cell)) for i in range(4))
    polar=PolarSection(lo,cap)
    base=[b for b in EDGES if next(t for t in b if t)>0 and
          not(all(t>=0 for t in b) and b.index(0) in deleted)]
    assert len(set(base))==16-len(deleted)
    sections=[polar.section(b) for b in rays+base]
    for d in deleted:
        for o in permutations(k for k in range(4) if k!=d):
            order=(*o,d)
            points,strict=chamber(cell,deleted,order,diagonal_cone(rays))
            groups=[tuple(tuple(q[k] for k in order)+(q[-1],) for q in group) for group in sections]
            if not no_blockers(points,strict,groups,stats):
                return False,order
    return True,None

def root(total):
    return tuple(tuple(1-(4-total)/k if i>=4-k else F(1) for i in range(4)) for k in range(1,5))

def children(c):
    i,j=max(combinations(range(4),2),key=lambda ij:sum(abs(x-y) for x,y in zip(c[ij[0]],c[ij[1]])))
    m=tuple((a+b)/2 for a,b in zip(c[i],c[j]))
    return [c[:k]+(m,)+c[k+1:] for k in (i,j)]

def verify(path):
    data=json.loads(Path(path).read_text());total=F(data["total"]);cap=F(data["cap"])
    assert 2<total<=cap<=4
    stats=Counter()
    def visit(c,node,address):
        if isinstance(node,list):
            assert len(node)==2
            for k,(child,t) in enumerate(zip(children(c),node)):visit(child,t,address+str(k))
        elif node=="symmetric":
            assert cap<=F(57,20) and min(p[3] for p in c)>=F(17,25)
            stats["symmetric"]+=1
        elif isinstance(node,dict) and 'bands' in node:
            from paired_sections import check
            assert set(node)=={'bands'} and node['bands']
            top=total
            for lo_,hi_,sub in node['bands']:
                lo,hi=F(lo_),F(hi_)
                assert lo==top and lo<hi<=cap
                refined=tuple(tuple(v*lo/total for v in p) for p in c)
                assert all(0<=min(p[i] for p in refined)<=1 for i in range(3))
                check(refined,hi,sub,stats)
                top=hi
            assert top==cap
            stats['norm_partitions']+=1
        elif node=="third":
            assert min(v[2] for v in c)>=F(17,20);stats["third"]+=1
        elif node=="balanced":
            g=min(p[3] for p in c);m=min(p[1] for p in c)
            assert g>=F(71,100) or g>=F(7,10) and m>=F(3,4) or 3*g>2 and m*(2*g-1)>=(1-g)*(3*g-1)
            stats["balanced"]+=1
        elif node=="single":
            assert total>F(5,2) and all(single(tuple(tuple(p[k] for k in o+(3,)) for p in c))
                                   for o in permutations(range(3)))
            stats["single"]+=1
        else:
            if 'ch' in node:
                from paired_sections import check
                check(c,cap,node,stats)
                return
            ok,order=multi(c,cap,node["ds"],node["r"],stats)
            assert ok,(address,order,c,node)
            stats[f'merge_{len(node["ds"])}']+=1
    visit(root(total),data['tree'],'')
    print('Exact capped band',str(total),str(cap),dict(stats),flush=True)
    return stats

if __name__=='__main__':verify(sys.argv[1] if len(sys.argv)>1 else Path(__file__).with_name('band_certificate.json'))
