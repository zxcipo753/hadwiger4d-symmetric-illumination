"""Check complete bands in which thirteen lines cover the body."""
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
import json
from merger_band import children,root
from paired_sections import check

def verify():
    data=json.loads(Path(__file__).with_name('thirteen_bands.json').read_text())
    upper=F(89,25)
    for item in data['bands']:
        t,b=F(item['T']),F(item['cap'])
        assert 2<t<b==upper
        stats=Counter()
        def go(c,node):
            if isinstance(node,list):
                assert len(node)==2
                for v,k in zip(children(c),node):go(v,k)
                return
            if node=='diagonal':
                r=F(25,36)
                assert any(all(p[k]>=r*(1+sum(abs(p[k]-v) for v in p)) for p in c) for k in range(4))
                stats['convex_hull_diagonal']+=1
            elif node=='balanced':
                assert min(p[3] for p in c)>=F(7,10) and min(t-2*p[0] for p in c)>=F(7,5)
                stats['balanced']+=1
            else:
                assert len(node['ds'])-len(node['r'])>=3
                check(c,b,node,stats)
                corner=(1,1,1,t-3)
                if (t==F(33,10) and corner in c and tuple(node['ds'])==(0,1,2,3)
                    and tuple(map(tuple,node['r']))==((1,1,1,3),)):
                    stats['stated_corner']+=1
            stats['leaves']+=1
        go(root(t),item['tree']);upper=t
        if t==F(33,10):assert stats['stated_corner']>=1
        print('Thirteen-line band',t,b,dict(stats),flush=True)
    assert upper==F(data['minimum'])
    print('Uniform twenty-six endpoint',upper,flush=True)

if __name__=='__main__':verify()
