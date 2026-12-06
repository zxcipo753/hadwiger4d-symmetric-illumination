"""Exact simultaneous polar-blocker tests on a bounded primal polytope."""
from fractions import Fraction as F
from edge_mergers import introw
from itertools import combinations, permutations
from merger_band import (EDGES, PolarSection, chamber, clip, diagonal_cone, dot4, enforce, inequalities,
                         inhabited, interpolate, rank_three, value)

PAIRS = tuple(combinations(range(4),2))
TRIPLES = tuple(combinations(range(4),3))

def feasible_vertex(q,points,strict):
    scores = {x:value(q,x) for x in points}
    high = max(scores.values())
    return high>0 or (high==0 and inhabited([x for x in points if scores[x]==0],strict))

class Section:
    def __init__(self,polar,rows,b):
        self.vertices = polar.section(b)
        plane = (*b,0)
        active = {q:frozenset(h for h in rows if value(h,q)==0)|{plane} for q in self.vertices}
        self.edges = [(u,v) for u,v in combinations(self.vertices,2)
                      if rank_three(tuple(sorted(active[u]&active[v])))]

    def caps(self,points,strict):
        kept = set()
        for x in points:
            score = {q:value(x,q) for q in self.vertices}
            if max(score.values())<=0:
                continue
            kept.update(q for q,t in score.items() if t>=0)
            for u,v in self.edges:
                s,t = score[u],score[v]
                if s*t<0:
                    kept.add(interpolate(u,v,s,t) if s>0 else interpolate(v,u,t,s))
        for q in self.vertices:
            if q not in kept and feasible_vertex(q,points,strict):
                kept.add(q)
        return kept

def determinant_test(first,second,kind,sign,cell):
    assert sign in (-1,1) and 0<=kind<len(PAIRS)+len(TRIPLES)
    if kind < len(PAIRS):
        a,b = PAIRS[kind]
        return all(sign*(u[a]*v[b]-u[b]*v[a])>u[4]*v[4] for u in first for v in second)
    a,b,c = TRIPLES[kind-len(PAIRS)]
    for u in first:
        for v in second:
            ma,mb,mc = (sign*(u[i]*v[j]-u[j]*v[i]) for i,j in ((b,c),(a,c),(a,b)))
            if any(p[a]*ma-p[b]*mb+p[c]*mc<=u[4]*v[4] for p in cell):
                return False
    return True

def global_order(row,order):
    return tuple(row[order.index(k)] for k in range(4))+(row[4],)

def pair_projection_rows(cell):
    rows=[]
    for i,j in PAIRS:
        if any(not (0<p[i]<=1 and 0<p[j]<=1 and p[i]+p[j]>1) for p in cell):
            continue
        u=max((1-p[i])/p[j] for p in cell)
        v=max((1-p[j])/p[i] for p in cell)
        assert 0<=u<1 and 0<=v<1
        for sign in (-1,1):
            row=[F(0)]*4
            row[i]=sign*(1-v)
            row[j]=-sign*(1-u)
            rows.append(introw((*row,1-u*v)))
    return rows

def check(cell,cap,leaf,stats,widths=()):
    ds = tuple(leaf['ds'])
    rays = [tuple(r) for r in leaf['r']]
    assert ds and len(set(ds))==len(ds) and set(ds)<=set(range(4))
    assert len(rays)<len(ds) and all(len(b)==4 and any(b) for b in rays)
    enforce(cell,ds)
    lo = [max(F(0),min(p[i] for p in cell)) for i in range(4)]
    extra=[]
    if 'pair_planes' in leaf:
        assert leaf['pair_planes'] is True
        extra=pair_projection_rows(cell)
        stats['parameter_pair_cells']+=1
    for i,j,sign,bound in widths:
        assert 0<=i<j<4 and sign in (-1,1) and 1<=bound<=2
        for orient in (-1,1):
            row=[F(0)]*4;row[i]=orient;row[j]=orient*sign
            extra.append(introw((*row,bound)))
    rows = inequalities(lo,cap)+extra
    polar = PolarSection(lo,cap,extra)
    retained = [b for b in EDGES if next(x for x in b if x)>0
                and not(all(x>=0 for x in b) and b.index(0) in ds)]
    assert len(retained)==16-len(ds)
    sections = [Section(polar,rows,b) for b in rays+retained]
    def visit(points,strict,node):
        if isinstance(node,dict):
            if 'mixture' in node:
                assert set(node)=={'mixture'}
                k,certificate=node['mixture']
                assert 0<=k<len(sections) and certificate
                assert all(len(c)==4 and c[0]!=k and 0<=c[0]<len(sections) and
                           0<=c[1]<10 and c[2] in (-1,1) and type(c[3]) is int and c[3]>0
                           for c in certificate)
                if inhabited(points,strict):
                    target=sections[k].caps(points,strict)
                    partner={j:sections[j].caps(points,strict) for j,_,_,_ in certificate}
                    for u in target:
                        combined=0
                        for j,kind,sgn,weight in certificate:
                            def minors(v):
                                den=u[4]*v[4]
                                def det(a,b):return u[a]*v[b]-u[b]*v[a]
                                if kind<6:return [F(sgn*det(*PAIRS[kind]),den)]
                                a,b,c=TRIPLES[kind-6]
                                return [sgn*(p[a]*det(b,c)-p[b]*det(a,c)+p[c]*det(a,b))/den for p in cell]
                            m=min(value for v in partner[j] for value in minors(v))
                            combined+=weight*(m-1)
                        assert combined>0
                stats['combined_minors']+=1
                return
            assert set(node)=={'section','branches'}
            k=node['section']
            assert isinstance(k,int) and 0<=k<len(sections)
            selected={j for j,q in enumerate(sections[k].vertices)
                      if inhabited(points,strict) and feasible_vertex(q,points,strict)}
            branches=node['branches']
            assert {j for j,_ in branches}==selected and len(branches)==len(selected)
            for j,child in branches:
                plane=tuple(-z for z in sections[k].vertices[j])
                visit(clip(None,points,plane),strict,child)
            stats['section_cuts']+=1
            return
        if isinstance(node,int):
            if node<0:
                assert node==-1 and not inhabited(points,strict)
                stats['empty']+=1
            else:
                assert not inhabited(points,strict) or not any(
                    feasible_vertex(q,points,strict) for q in sections[node].vertices)
                stats['one_section']+=1
            return
        if len(node)==4:
            j,k,kind,s = node
            assert j!=k and min(j,k)>=0
            if inhabited(points,strict):
                u = sections[j].caps(points,strict)
                v = sections[k].caps(points,strict)
                assert determinant_test(u,v,kind,s,cell),(j,k,kind,s,len(u),len(v))
            stats['paired_2' if kind<6 else 'paired_3']+=1
            return
        k,m,children = node
        assert 0<=k<4 and len(children)==2 and isinstance(m,int)
        plane = tuple(16384*int(i==k) for i in range(4))+(m,)
        for h,child in zip((plane,tuple(-v for v in plane)),children):
            visit(clip(None,points,h),strict,child)
    orders = [(*o,d) for d in ds for o in permutations(k for k in range(4) if k!=d)]
    assert len(orders)==len(leaf['ch'])
    for order,node in zip(orders,leaf['ch']):
        points,strict = chamber(cell,ds,order,diagonal_cone(rays))
        points = {global_order(x,order):frozenset(global_order(h,order) for h in active)
                  for x,active in points.items()}
        strict=[global_order(h,order) for h in strict]
        if isinstance(node,dict) and 'vertex_ridge' in node:
            assert set(node)=={'vertex_ridge'}
            assert any(min(b)>=0 and sum(t>0 for t in b)>=2 for b in rays+retained) or sum(cell[0])>3
            h,i,j,d=order
            pref=[(p[h],p[h]+p[i],-p[d]) for p in cell]
            indices=[k for k,x in enumerate(pref) if not any(all(a<=b for a,b in zip(y,x))
                     and (y!=x or l<k) for l,y in enumerate(pref) if l!=k)]
            expected=set()
            for k in indices:
                p=cell[k]
                local,ss=chamber([p],ds,order,diagonal_cone(rays))
                Q={global_order(x,order):frozenset(global_order(row,order) for row in act)
                   for x,act in local.items()}
                ss=[global_order(row,order) for row in ss]
                cube=tuple(int(a==h) for a in range(4))+(1,)
                Q={x:a|{cube} for x,a in Q.items() if value(cube,x)==0}
                planes={1:global_order((-1,1,0,0,0),order)}
                if p[h]<1:planes[7]=introw((*p,1))
                for z,bnd in planes.items():
                    code=str(32*k+z);expected.add(code)
                    face={x:a|{bnd} for x,a in Q.items() if value(bnd,x)==0}
                    visit(face,ss,node['vertex_ridge'][code])
            assert set(node['vertex_ridge'])==expected
            stats['vertex_ridge_chambers']+=1
        elif isinstance(node,dict) and ('fan' in node or 'ridge' in node):
            mode='ridge' if 'ridge' in node else 'fan'
            assert set(node)=={mode}
            h,i,j,d=order
            a=min(p[h] for p in cell)
            t=min(p[h]+p[i] for p in cell)
            g=max(p[d] for p in cell)
            planes={'1':(-1,1,0,0,0)}
            if a<1:
                planes['7']=introw((a,t-a,sum(cell[0])-g-t,g,1))
            assert set(planes)==set(node[mode])
            if mode=='ridge':
                assert any(min(b)>=0 and sum(t>0 for t in b)>=2 for b in rays+retained) or sum(cell[0])>3
                cube=tuple(int(k==h) for k in range(4))+(1,)
                points={x:v|{cube} for x,v in points.items() if value(cube,x)==0}
            for key,local_plane in planes.items():
                plane=global_order(local_plane,order)
                face={x:v|{plane} for x,v in points.items() if value(plane,x)==0}
                visit(face,strict,node[mode][key])
            stats['cube_ridges' if mode=='ridge' else 'radial_chambers']+=1
        else:
            visit(points,strict,node)
    stats['joint_cells']+=1
