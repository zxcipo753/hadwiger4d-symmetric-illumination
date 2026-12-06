"""Rebuild the polar boxes and check their simultaneous-blocker certificates."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json
from paired_sections import check

def verify():
    records = json.loads(Path(__file__).with_name('polar_boxes.json').read_text())
    domains = [
        ('299/100', ('197/200','1'), ('197/200','1'), ('49/100','51/100')),
        ('14/5', ('49/50','1'), ('49/50','1'), ('39/100','41/100')),
        ('5/2', ('49/50','1'), ('49/50','1'), ('6/25','13/50')),
        ('3', ('9/10','23/25'), ('3/4','77/100'), ('3/4','77/100')),
        ('3', ('19/20','97/100'), ('22/25','9/10'), ('69/100','71/100')),
    ]
    assert len(records)==len(domains)
    stats = Counter()
    for record,domain in zip(records,domains):
        total = F(record['total'])
        ends = tuple(tuple(map(F,end)) for end in record['ends'])
        assert total==F(domain[0]) and ends==tuple(tuple(map(F,v)) for v in domain[1:])
        cap = F(record['cap'])
        assert cap==F(31,10)
        corners = [(*r,total-sum(r)) for r in product(*ends)]
        assert all(min(p)>=0 and max(p)<=1 for p in corners)
        check(corners,cap,record['proof'],stats)
        print("Checked polar box",total,ends,flush=True)
    print("Paired polar sections:",dict(stats),flush=True)
if __name__=='__main__':
    verify()
