"""Replay the six chosen lines on every signed tube, using exact fractions and ranks."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
import json
from pathlib import Path
from contact_types import axes, pairs, signs, types

def subsets(indices):
    return [a for n in range(1,len(indices)+1) for a in combinations(indices,n)]

def dot(x,y):
    return sum(a*b for a,b in zip(x,y))

@lru_cache(None)
def transverse_section(b):
    # Construct a superset of the section vertices: all crossing chords suffice.
    # Using the actual edge graph avoids spurious nonextreme maximizers.
    vertices=[v for v in product((-1,0,1),repeat=4) if sum(map(abs,v))==2]
    scores=[dot(b,v) for v in vertices]
    output={tuple(map(F,v)) for v,h in zip(vertices,scores) if h==0}
    for i,j in combinations(range(24),2):
        u,v=vertices[i],vertices[j]; h,k=scores[i],scores[j]
        if h*k<0 and dot(u,v)==1:
            output.add(tuple(F(h*y-k*x,h-k) for x,y in zip(u,v)))
    return tuple(sorted(output))

@lru_cache(None)
def top_faces(b,twice_v):
    sec=transverse_section(b)
    scores=[dot(q,twice_v)/2 for q in sec]
    hi=max(scores)
    top=[q for q,h in zip(sec,scores) if h==hi]
    gap=min((hi-h for h in scores if h!=hi),default=F(1))
    return hi,top,gap

@lru_cache(None)
def easy_transverse(b,v):
    # Eliminate the scalar step for the sum of the two largest magnitudes.
    lo,hi=None,None
    for i,j in pairs:
        for s,t in product((-1,1),repeat=2):
            n=8*(s*v[i]+t*v[j])-15
            den=8*(s*b[i]+t*b[j])
            if den>0:
                z=F(n,den);lo=z if lo is None else max(lo,z)
            if den<0:
                z=F(n,den);hi=z if hi is None else min(hi,z)
            if den==0 and n>0:return False
    return lo is None or hi is None or lo<=hi

def extra_transverse(b,v,G,diffuse=False):
    hi,face,gap=top_faces(b,v)
    if hi<1:return hi<=1-F(1,128)
    if hi>1 or gap<F(1,128):return False
    for i in axes:
        for j in axes:
            if i==j:continue
            for s,t in product((-1,1),repeat=2):
                if s*t in G[i,j]:continue
                if all(s*q[i]==1 and t*q[j]>=F(1,128) for q in face):return True
    if diffuse:
        # A whole exposed face can force a double entry, or a sum of forbidden signs.
        for i in axes:
            for s in (-1,1):
                if any(s*q[i]!=1 for q in face):continue
                if any(all(t*q[j]==1 for q in face) for j in axes if j!=i for t in (-1,1)):
                    return True
                missing=[(j,t) for j in axes if j!=i for t in (-1,1) if s*t not in G[i,j]]
                for n in (2,3):
                    for group in combinations(missing,n):
                        if len({j for j,t in group})!=n:continue
                        if all(sum(t*q[j] for j,t in group)>=F(1,32) for q in face):return True
    return False

def support_pairs(U,Z,s,G,diffuse=False):
    out=[]
    for A in subsets(U):
        for B in subsets(Z):
            if diffuse and len(A)+len(B)==2:continue
            if len(A)==1 and any(-s[A[0]]*s[j] not in G[A[0],j] for j in B):continue
            if len(B)==1 and any(-s[i]*s[B[0]] not in G[B[0],i] for i in A):continue
            out.append((A,B))
    return tuple(out)

@lru_cache(60000)
def favourable(opts,w):
    for A,B in opts:
        low=min(w[i] for i in A);high=max(w[j] for j in B)
        if low<high or (low==high and all(w[i]==low for i in A+B)):return False
    return True

def verify_record(code,extra,stats,diffuse=False):
    G={}
    for (i,j),digit in zip(pairs,code):G[i,j],G[j,i]=types[int(digit)]
    rays=[(s,(0,0,0,0)) for s in signs]
    transverse=[]
    assert len(extra)<=(7 if diffuse else 6)
    for row in extra:
        assert all(type(v) is int for v in row)
        if len(row)==4:
            assert any(row) and max(map(abs,row))<=4
            transverse.append(tuple(row))
        else:
            assert len(row)==5 and 0<=row[0]<8 and all(0<=v<=3 for v in row[1:])
            rays.append((signs[row[0]],row[1:]))
    @lru_cache(None)
    def supports(U,Z,s):return support_pairs(U,Z,s,G,diffuse)
    @lru_cache(None)
    def near(b,v):
        if easy_transverse(b,v):return True
        graph_tests={'000000','100000','300000','700000','001100','003100','007100','003300','007300','007700'} if diffuse else {'333700'}
        return code in graph_tests and extra_transverse(b,v,G,diffuse)
    def excluded(U,N,v):
        return any(v[i]*v[j] in G[i,j] and all(-v[i]*v[k] not in G[i,k]
                   for k in N if k!=i and k!=j) for i in U for j in U if i!=j)
    for U in subsets(axes):
        Z=tuple(j for j in axes if j not in U)
        if not Z:continue
        for tail in product((-1,1),repeat=len(U)-1):
            labels=dict(zip(U,(1,)+tail));v=tuple(2*labels.get(i,0) for i in axes)
            for f in axes:
                uf=tuple(i for i in U if i!=f);zf=tuple(j for j in Z if j!=f)
                for sf in ((labels[f],) if f in U else (-1,1)):
                    x=dict(labels);x[f]=sf
                    mid=list(v);mid[f]=sf;mid=tuple(mid)
                    N=tuple(sorted(set(uf)|{f}))
                    active_signs=[s for s in signs if len({s[i]*x[i] for i in N})==1]
                    interior=(uf and zf and not excluded(uf,N,x) and
                              all(supports(uf,zf,s) for s in active_signs))
                    endcut=excluded(U,U,x)
                    ordinary=[(s,w,s[U[0]]*x[U[0]]) for s,w in rays
                              if len({s[i]*x[i] for i in U})==1]
                    for k in range(0 if diffuse else -1,9):
                        stats['strata']+=1
                        wide=k==8
                        if (k>=int(diffuse) and not interior) or (not wide and endcut):
                            continue
                        if any(near(b,v) and (not wide or near(b,mid)) for b in transverse):
                            stats['transverse']+=1
                            continue
                        for s,w,orient in ordinary:
                            match=orient*s[f]==sf
                            if wide and not match:continue
                            low=max(0,k);high=min(8,k+1)
                            offset=low if f in U else (-low if match else high)
                            ranks=tuple(2*t+(offset if i==f else 0) for i,t in enumerate(w))
                            if favourable(supports(U,Z,s),ranks):break
                        else:raise AssertionError((code,U,x,f,k,extra))
                        stats['ranked']+=1

def check_scale(R,rho,den_exp):
    theta=rho/128;tau=theta*rho*rho/256;eps=tau/32
    assert eps==F(1,2**den_exp)
    a=R/32;eta=a*a/64;g=R/36
    assert eta>256*rho and a<=F(1,512)
    assert (15*a/16)**2>2*eta and 15*a/16*(1-g)>eta+g
    assert a/112>eta+6*(2*theta+tau)
    assert 2*(1-g)*(1-2*theta-tau)-2*g>1
    assert max(rho,g)<R/2 and 65*a/64-rho>=a and R/4-rho>=a
    assert F(1,2)-7*R>=eta/8
    assert R/4-F(15,2)*65*a/64-7*eta/2>=eta/8
    assert 65*a/128-7*eta/2>=eta/8
    assert 126*theta<rho and 40*tau/(theta*rho)+10*tau<rho
    assert theta*(32*rho-7*rho)>eps+4*tau+2*theta*rho
    nu=rho/2
    assert 256*nu<=eta and F(1,128)-256*nu>a
    assert nu>eps/2+2*(2*theta+tau)
    assert 1-eps-3*eps/(2*tau)>F(9,10)
def constants():
    for k in range(7):check_scale(F(1,16*36**k),F(1,2**95),305)
    for k in range(2):check_scale(F(1,512*36**k),F(1,2**53),179)
    check_scale(F(1,512),F(1,2**43),149)
def verify():
    folder=Path(__file__).resolve().parent
    data=json.loads((folder/'sliding_lines.json').read_text())
    original=json.loads((folder/'contact_certificate.json').read_text())
    assert set(data)==set(original) and len(data)==3519
    constants()
    stats=Counter()
    for code,rows in data.items():verify_record(code,rows,stats)
    print('Sliding coordinate:',len(data),'contact orbits, at most six extra lines;',dict(stats))
    diffuse=json.loads((folder/'diffuse_lines.json').read_text())
    assert set(diffuse)==set(original)
    rho=F(1,2**40);theta=rho/128;R=F(1,512);a=R/32;eta=a*a/64
    tau=theta*rho/256;eps=tau/32;nu=rho/8
    assert eta==64*rho and eps==F(1,2**100)
    assert 126*theta<rho and 80*tau/theta+10*tau<rho
    assert theta*(eta/8-7*rho)>eps+4*tau
    assert 256*nu<=eta and 256*nu<R and nu>2*(2*theta+tau)+eps/2
    assert F(1,32)-768*nu>3*a and F(1,128)-256*nu>a
    assert rho<eta/2 and a+rho<=65*a/64 and R/4-rho>=a
    assert a/112>eta+6*(2*theta+tau)
    stats=Counter()
    for code,rows in diffuse.items():verify_record(code,rows,stats,True)
    print('No double pair:',len(data),'contact orbits, at most seven extra lines;',dict(stats))
if __name__=='__main__':verify()
