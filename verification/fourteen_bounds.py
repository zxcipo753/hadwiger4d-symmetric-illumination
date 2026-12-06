"""Check fourteen-line parameter regions and their exact volumes."""
from collections import Counter
from fractions import Fraction
from pathlib import Path
import json
from merger_band import children,root
from paired_sections import check

def verify():
    folder=Path(__file__).resolve().parent
    regions=json.loads((folder/'fourteen_bands.json').read_text())
    limit=Fraction(json.loads((folder/'thirteen_bands.json').read_text())['minimum'])
    for region in regions:
        anchor,cap=map(Fraction,(region['anchor'],region['cap']))
        assert 3<anchor<cap and cap>=limit
        stats=Counter()
        def visit(cell,node):
            if node is None:
                stats['unclassified']+=1
                return Fraction(0)
            if isinstance(node,list):
                assert len(node)==2
                return sum(visit(child,part) for child,part in zip(children(cell),node))/2
            bounding_cap=cap
            if isinstance(node,dict) and 'outer' in node:
                assert set(node)=={'outer','proof'}
                bounding_cap=Fraction(node['outer'])
                assert bounding_cap>=cap
                node=node['proof']
            if node=='balanced':
                assert all(min(vertex)>=Fraction(7,10) for vertex in cell)
            else:
                assert len(node['ds'])-len(node['r'])>=2
                check(cell,bounding_cap,node,stats)
                corner=(1,1,1,anchor-3)
                if (anchor==Fraction(13,4) and corner in cell and tuple(node['ds'])==(0,1,2)
                    and tuple(map(tuple,node['r']))==((1,1,1,4),)):
                    stats['stated_corner']+=1
            stats['covered']+=1
            return Fraction(1)
        simplex=root(anchor)
        assert all(min(vertex)>=0 for vertex in simplex)
        fraction=visit(simplex,region['tree'])
        assert fraction==Fraction(region['fraction']) and 0<fraction<=1
        if anchor==Fraction(13,4):
            assert stats['stated_corner']>=1
        if fraction==1:
            limit=min(limit,anchor)
        print('Fourteen-line region',anchor,cap,'physical fraction',fraction,dict(stats),flush=True)
    print('Uniform twenty-eight upper endpoint',limit,flush=True)

if __name__=='__main__':verify()
