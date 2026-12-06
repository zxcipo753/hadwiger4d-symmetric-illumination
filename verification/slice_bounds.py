"""Check the physical parts of the certified cells in a fixed-sum normal slice."""
from collections import Counter
from fractions import Fraction as F
from itertools import permutations
from pathlib import Path
import json
from merger_band import children,root,single
from paired_sections import check
from physical_volume import positive_part

def clipped(cell):
    vertices=set(v for v in cell if v[-1]>=0)
    for i,x in enumerate(cell):
        for y in cell[i+1:]:
            if x[-1]*y[-1]<0:
                w=-x[-1]/(y[-1]-x[-1])
                vertices.add(tuple((1-w)*a+w*b for a,b in zip(x,y)))
    return tuple(sorted(vertices))

def verify():
    data=json.loads(Path(__file__).with_name('partial_slice.json').read_text())
    T,B=F(data['anchor']),F(data['cap'])
    assert (T,B)==(F(27,10),F(14,5))
    stats=Counter()
    def leaf(p,node,widths=()):
        if isinstance(node,str):
            if node=='third':assert min(z[2] for z in p)>=F(17,20)
            elif node=='single':
                assert T>F(5,2)
                assert all(single(tuple(tuple(q[k] for k in (*o,3)) for q in p)) for o in permutations(range(3)))
            else:raise AssertionError(node)
            stats[node]+=1
        elif 'width' in node:
            assert set(node)=={'width'}
            i,j,s,plus,minus=node['width'];s=F(s)
            assert 0<=i<j<4 and 1<=s<=2
            leaf(p,plus,widths+((i,j,1,s),))
            leaf(p,minus,widths+((i,j,-1,3-s),))
            stats['width_disjunctions']+=1
        else:check(p,B,node,stats,widths)
    def go(cell,node):
        if isinstance(node,list):
            assert len(node)==2
            return sum(go(v,t) for v,t in zip(children(cell),node))/2
        if node is None:stats['uncovered_leaves']+=1;return F(0)
        p=clipped(cell)
        if node=='outside':assert not p
        else:
            assert p and all(sum(z)==T and 1>=z[0]>=z[1]>=z[2]>=z[3]>=0 for z in p)
            leaf(p,node)
            stats['covered_leaves']+=1
        return positive_part(tuple(q[3] for q in cell))
    c=root(T);fraction=go(c,data['tree'])/positive_part(tuple(q[3] for q in c))
    assert fraction==F(data['fraction']) and 0<fraction<1
    print('Verified partial slice',T,B,'fraction',fraction,dict(stats),flush=True)

if __name__=='__main__':verify()
