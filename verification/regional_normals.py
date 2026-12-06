"""Check the seven boxes of rescaled maximizing normals with a common incidence bound."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json
from paired_sections import check

def verify():
    locations = [
        ('27/10', '57/20', (96,85,54)), ('27/10', '11/4', (95,73,62)),
        ('5/2', '13/5', (96,83,48)), ('12/5', '5/2', (98,94,27)),
        ('23/10', '12/5', (99,97,21)), ('11/5', '23/10', (99,98,15)),
        ('43/20', '11/5', (99,98,11)),
    ]
    proofs=json.loads(Path(__file__).with_name('regional_normals.json').read_text())
    assert len(proofs)==len(locations)
    stats=Counter()
    for (t,b,centre),record in zip(locations,proofs):
        assert record[:4]==[t,b,list(centre),'1/200']
        T,B=F(t),F(b)
        assert 2<T<=B
        cell=[]
        for signs in product((-1,1),repeat=3):
            v=tuple(F(x,100)+F(s,200) for x,s in zip(centre,signs))
            cell.append((*v,T-sum(v)))
        assert all(0<=q<=1 for p in cell for q in p)
        check(cell,B,record[4],stats)
        print('Regional interval',t,b,centre,flush=True)
    print('Regional sections',dict(stats),flush=True)

if __name__=='__main__':verify()
