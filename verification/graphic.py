"""Exact projected sections and full boundary covers for graphic coordinate rows."""
from fractions import Fraction as F
from itertools import product,combinations,permutations
from functools import lru_cache,reduce
from math import gcd
from pathlib import Path
import json
axes=tuple(range(4));pairs=tuple(combinations(axes,2))
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cross(a,b):
    return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def targets(edges):
    data={(v,2) for v in product((-1,1),repeat=4)}
    for n in range(1,5):
        for S in combinations(axes,n):
            comp={S[0]}
            for _ in S:
                for i,j in edges:
                    if i in S and j in S and (i in comp or j in comp):comp.update((i,j))
            if len(comp)==n:
                for sig in (1,-1):data.add((tuple(sig if i in S else 0 for i in axes),1))
    return sorted(data)
def section(rows,b):
    j=next(i for i,j_ in enumerate(b) if j_)
    if b[j]<0:b=tuple(-v for v in b)
    ids=[i for i in axes if i!=j]
    # q_j is eliminated using orthogonality to b.
    A=[(tuple(b[j]*u[i]-u[j]*b[i] for i in ids),h*b[j]) for u,h in rows]
    out=set()
    for (a,h),(c,k),(d,m) in combinations(A,3):
        v=cross(c,d);det=dot(a,v)
        if det==0:continue
        w=cross(d,a);t=cross(a,c)
        y=tuple((h*v[i]+k*w[i]+m*t[i])*(1 if det>0 else -1) for i in range(3))
        dh=abs(det)
        if any(dot(f,y)>g*dh for f,g in A):continue
        q=[0]*4
        for i,z in zip(ids,y):q[i]=z*b[j]
        q[j]=-sum(z*b[i] for i,z in zip(ids,y))
        vals=tuple(q)+(dh*b[j],)
        fac=reduce(gcd,vals,0)
        out.add(tuple(z//fac for z in vals))
    assert out
    return tuple(sorted(out))
def test(code,record):
    E=[p for p,bit in zip(pairs,code) if bit=='1']
    P=targets(E);rays=record['rays'];bound=F(record['bound']);B=bound.numerator;D=bound.denominator
    assert 0<bound<1 and 1<=len(rays)<=15
    assert all(len(b)==4 and any(b) and all(type(v) is int for v in b) for b in rays)
    sections=[section(P,tuple(b)) for b in rays]
    maxdepth=record['depth']
    # Use one oriented facet from each antipodal pair of cube facets.
    count=0
    for h in axes:
        others=[i for i in axes if i!=h]
        scale=2**maxdepth
        @lru_cache(24000)
        def masks(pt):
            masks=[]
            v=list(pt);v.insert(h,scale);v=tuple(v)
            denominators=[scale]+[s*(v[i]-v[j]) for i,j in E for s in (1,-1)]
            for S in sections:
                score=max(F(q[0]*v[0]+q[1]*v[1]+q[2]*v[2]+q[3]*v[3],q[4]) for q in S)
                masks.append(sum(1<<k for k,den in enumerate(denominators) if den>0 and score*D<=den*B))
            return tuple(masks)
        def walk(bounds,depth):
            nonlocal count
            common=None
            for pt in product(*bounds):
                m=masks(pt)
                common=m if common is None else tuple(x&y for x,y in zip(common,m))
                if not any(common):break
            if any(common):
                count+=1;return
            if depth>=maxdepth:
                raise AssertionError((code,h,bounds,depth))
            lo,hi=bounds[depth%3]
            mid=(lo+hi)//2
            assert lo<mid<hi
            for a in ((lo,mid),(mid,hi)):
                child=list(bounds);child[depth%3]=a
                walk(child,depth+1)
        walk([(-scale,scale)]*3,0)
        masks.cache_clear()
    return count
def verify():
    records=json.loads(Path(__file__).with_name('graphic_covers.json').read_text())
    expected={'100000':15,'100001':14,'110000':12,'110010':7,'110100':11,
              '111000':7,'110011':6,'111100':6,'111110':6,'111111':6}
    assert set(expected)==set(records)
    graphs=set();s=F(129,128)
    for code,data in records.items():
        edge={p for p,k in zip(pairs,code) if k=='1'}
        orbit={tuple(sorted(tuple(sorted((a[i],a[j]))) for i,j in edge)) for a in permutations(axes)}
        assert not (graphs&orbit);graphs|=orbit
        assert len(data['rays'])==expected[code]
        h=max(sum(int(z!=0) for z in row) for row,k in targets(edge) if k==1)
        assert s**h*F(data['bound'])<1
        print('Graphic cover',code,len(data['rays']),test(code,data),flush=True)
    assert len(graphs)==63 and s**4<2
    assert 2/F(63,64)==F(128,63) and 2/F(15,16)==F(32,15)
if __name__=='__main__':verify()
