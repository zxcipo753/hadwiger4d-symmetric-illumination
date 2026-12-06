"""Replay the adaptive simplex proof with homogeneous integer vertex enumeration."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, permutations
from pathlib import Path
import json
from exact_three import excluded, verify_identity
from edge_mergers import AXES, cross4, introw, meets, normalize, primal_vertices

def value(r, x):
    return sum(a*b for a,b in zip(r[:4],x[:4]))-r[4]*x[4]

def single(cell):
    u,v,w,g=(min(row[i] for row in cell) for i in range(4))
    assert min(v+w-g for _,v,w,g in cell)>0
    c=max((1-a)/(b+d-e) for a,b,d,e in cell)
    if not 0<=c<1:
        return False
    low=(1-F(3,2)*c)/(1-c)
    if low<=0 or 2*low**2<=1:
        return False
    quad=lambda y:(u+v)*y*y-y-u/2
    assert 2*(u+v)*low>1
    if quad(low)>0:
        return True
    if quad(1)<=0:
        return False
    a,b=low,F(1)
    for _ in range(30):
        m=(a+b)/2
        if quad(m)<0:
            a=m
        else:
            b=m
    if b>=1:
        return False
    def bound(y):
        s=1/(2*y)
        return (1-c)*y+c*(s+(1+w*(s-y))/v)
    return max(bound(low),bound(b))<1

@lru_cache(256)
def dual_vertices(lo,b):
    assert b[0]==1
    rows=list(AXES)+[tuple(-a for a in v) for v in AXES]
    rows.extend(tuple(lo[j]*AXES[i][k]-lo[i]*AXES[j][k] for k in range(4))
                for i,j in permutations(range(4),2))
    projected=tuple(set(introw(tuple(v[k]-v[0]*b[k] for k in range(1,4))+(1,)) for v in rows))
    lifted=set()
    for triple in combinations(projected,3):
        pt=normalize(cross4(*(t[:3]+(-t[3],) for t in triple)))
        if pt and meets(projected,pt):
            lifted.add(introw((-sum(n*a for n,a in zip(pt[:3],b[1:])),)+pt))
    assert lifted and all(q[-1]>0 and sum(q[i]*b[i] for i in range(4))==0 for q in lifted)
    return lifted

def ray_proof(cell,b,deleted=(2,3),hybrid=False):
    lo=tuple(min(p[i] for p in cell) for i in range(4))
    total=sum(cell[0])
    assert all(total-2*max(p[d] for p in cell)>1 for d in deleted)
    dual=dual_vertices(lo,b)
    for d,e in (deleted,deleted[::-1]):
        for h,i,j in permutations(k for k in range(4) if k!=d):
            order=(h,i,j,d)
            if hybrid and j!=e:
                chamber=tuple(tuple(p[k] for k in order) for p in cell)
                if single(chamber) or excluded(chamber):continue
            a=min(p[h] for p in cell)
            t=min(p[h]+p[i] for p in cell)
            g=max(p[d] for p in cell)
            extra=(-1,0,-1,1,-1) if e!=j else (-1,-1,0,1,-1)
            strict=((-1,0,-1,-1,-1),extra,(0,0,-1,-1,0),(0,0,-1,0,0))
            rows=((1,0,0,0,1),(-1,1,0,0,0),(0,-1,1,0,0),(0,0,-1,1,0),
                  introw((a,t-a,total-g-t,g,1)),*strict)
            primal=primal_vertices(rows)
            def inhabited(points):
                return all(any(value(r,x)<0 for x in points) for r in strict)
            if not inhabited(primal):
                continue
            for q in dual:
                plane=tuple(q[k] for k in (h,i,j,d))+(q[4],)
                scores=[(value(plane,x),x) for x in primal]
                if any(s>0 for s,_ in scores) or inhabited([x for s,x in scores if s==0]):
                    return False
    return True

def verify(path=None):
    path=Path(path or Path(__file__).with_name("tuned_certificate.json"))
    verify_identity()
    data=json.loads(path.read_text())
    total=F(data["total"])
    hybrid=data.get("hybrid",False)
    assert 3<total<4
    simplex=tuple(tuple(1-(4-total)/k if i>=4-k else F(1) for i in range(4)) for k in range(1,5))
    counts=Counter()
    rays=set()
    def visit(node,c,depth):
        assert all(sum(p)==total and tuple(sorted(p,reverse=True))==p and 0<=p[-1]<=p[0]<=1 for p in c)
        if isinstance(node,list):
            assert len(node)==2
            i,j=max(combinations(range(4),2),key=lambda ix:sum(abs(a-b) for a,b in zip(c[ix[0]],c[ix[1]])))
            mid=tuple((u+v)/2 for u,v in zip(c[i],c[j]))
            for k,child in zip((i,j),node):
                visit(child,c[:k]+(mid,)+c[k+1:],depth+1)
            return
        if node=="balanced":
            g=min(p[3] for p in c)
            m=min(p[1] for p in c)
            assert g>=F(71,100) or (g>=F(7,10) and m>=F(3,4)) or (3*g>2 and m*(2*g-1)>=(1-g)*(3*g-1))
            counts[node]+=1
        elif node=="single" or isinstance(node,dict) and "single" in node:
            d=3 if node=="single" else node["single"]
            assert d in range(4) and total>3
            assert all(single(tuple(tuple(p[k] for k in o+(d,)) for p in c)) for o in permutations(k for k in range(4) if k!=d)),c
            counts["single"]+=1
        elif isinstance(node,dict) and "three" in node:
            d=node["three"]
            assert d in range(4)
            assert all(excluded(tuple(tuple(p[k] for k in o+(d,)) for p in c)) for o in permutations(k for k in range(4) if k!=d)),c
            counts["three"]+=1
        else:
            b=tuple(map(F,node["ray"]))
            ds=tuple(node.get("delete",(2,3)))
            assert len(set(ds))==2 and all(i in range(4) for i in ds)
            assert ray_proof(c,b,ds,hybrid),(c,b,ds)
            rays.add((b,ds))
            counts["tuned"]+=1
    visit(data["tree"],simplex,0)
    print("Uniform endpoint",total,dict(counts),"distinct tuned lines and index pairs",len(rays),flush=True)
    return counts,rays

if __name__=="__main__":
    import sys
    verify(sys.argv[1] if len(sys.argv)>1 else None)
