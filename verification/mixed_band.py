"""Check the scaled polar row chosen on each leaf of a parameter band."""
from collections import Counter
from fractions import Fraction as F
from itertools import permutations
from pathlib import Path
import json
from merger_band import root,children,multi,single
from paired_sections import check
from physical_volume import positive_part

def verify_file(path):
    data=json.loads(Path(path).read_text())
    anchor=F(data['total']);cap=F(data['cap']);minimum=F(data.get('minimum',anchor))
    assert 2<anchor<=minimum<=cap<=4
    partial='fraction' in data;stats=Counter();scale=Counter()
    def leaf(c,tag,total,upper):
        if isinstance(tag,list):
            assert len(tag)==2
            for v,t in zip(children(c),tag):leaf(v,t,total,upper)
            return
        if tag=='third':
            assert min(p[2] for p in c)>=F(17,20)
        elif tag=='symmetric':
            assert min(p[3] for p in c)>=F(17,25) and upper<=F(57,20)
        elif tag=='single':
            assert total>F(5,2)
            assert all(single(tuple(tuple(p[k] for k in (*o,3)) for p in c)) for o in permutations(range(3)))
        elif tag=='balanced':
            g=min(p[3] for p in c);b=min(p[1] for p in c)
            assert g>=F(71,100) or g>=F(7,10) and b>=F(3,4) or 3*g>2 and b*(2*g-1)>=(1-g)*(3*g-1)
        elif 'ch' in tag:
            check(c,upper,tag,stats);return
        elif 'ds' in tag:
            assert multi(c,upper,tag['ds'],tag['r'],stats)[0];return
        else:raise AssertionError('unknown leaf')
        stats[tag]+=1
    anchor_mass=F(0)
    def visit(c,node,depth=0):
        nonlocal anchor_mass
        if isinstance(node,list):
            assert len(node)==2
            return sum(visit(v,t,depth+1) for v,t in zip(children(c),node))/2
        mass=positive_part(tuple(p[3] for p in c))
        if node is None:
            assert partial
            stats['uncertified']+=1
            return F(0)
        if isinstance(node,dict) and 'absent' in node:
            assert set(node)=={'absent'} and node['absent'] is True
            assert min(p[0] for p in c)>anchor/minimum or max(p[3] for p in c)<0
            stats['empty_parameter']+=1
            return mass
        cost=anchor
        if isinstance(node,dict) and 'lift' in node:
            assert set(node)=={'lift'}
            t,cert=node['lift'];t=F(t)
            assert anchor<=t<=minimum
            target=tuple(tuple(q*t/anchor for q in p) for p in c)
            leaf(target,cert,t,cap);scale[str(t)]+=1;cost=t
        elif isinstance(node,dict) and 'windows' in node:
            assert set(node)=={'windows'} and node['windows']
            top=F(node['windows'][0][0])
            assert anchor<=top<=minimum
            scale[str(top)]+=1;cost=top
            for x,y,cert in node['windows']:
                x,y=F(x),F(y)
                assert x==top and top<y<=cap
                target=tuple(tuple(q*x/anchor for q in p) for p in c)
                leaf(target,cert,x,y);top=y
            assert top==cap
            stats['narrow_windows']+=1
        elif isinstance(node,dict) and 'bands' in node:
            assert set(node)=={'bands'};top=anchor
            for x,y,cert in node['bands']:
                x,y=F(x),F(y)
                assert x==top and top<y<=cap
                target=tuple(tuple(q*x/anchor for q in p) for p in c)
                leaf(target,cert,x,y);top=y
            assert top==cap
            stats['partition']=stats.get('partition',0)+1
        else:
            leaf(c,node,anchor,cap);scale[str(anchor)]+=1
        if cost==anchor:anchor_mass+=mass/2**depth
        return mass
    top=root(anchor)
    volume=visit(top,data['tree'])/positive_part(tuple(p[3] for p in top))
    if partial:assert volume==F(data['fraction'])
    else:assert volume==1
    fraction=anchor_mass/positive_part(tuple(p[3] for p in top))
    if 'anchor_fraction' in data:assert fraction==F(data['anchor_fraction'])
    print('Certified fraction at the anchor:',fraction,flush=True)
    print('Scaled band',anchor,minimum,cap,'physical fraction',volume,'leaf norms',dict(scale),dict(stats),flush=True)
    return stats
if __name__=='__main__':
    import sys
    verify_file(sys.argv[1])
