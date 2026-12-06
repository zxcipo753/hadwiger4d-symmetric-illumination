"""Exact symmetric chamber tests for removing up to four positive edge pairs."""
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from itertools import combinations
from merger_band import EDGES, PolarSection, chamber, clip, inequalities, inhabited
from paired_sections import Section, determinant_test, feasible_vertex

def proof(r,depth=1):
    order=(0,1,2,3)
    cell=[(r,)*4]
    points,strict=chamber(cell,order,order,True)
    polar=PolarSection(cell[0],F(4))
    lines=[(1,1,1,1)]+[b for b in EDGES if next(v for v in b if v)>0 and min(b)<0]
    sections=[Section(polar,inequalities(cell[0],F(4)),b) for b in lines]
    counts=Counter()
    def test(points,level,used):
        if not inhabited(points,strict):return True
        good=[[q for q in s.vertices if feasible_vertex(q,points,strict)] for s in sections]
        if any(not v for v in good):
            counts['individual']+=1
            return True
        ids=sorted(range(len(good)),key=lambda k:len(good[k]))
        caps={}
        for j,k in enumerate(ids):
            caps[k]=sections[k].caps(points,strict)
            for l in ids[:j]:
                for kind in range(6):
                    for sign in (1,-1):
                        if determinant_test(caps[k],caps[l],kind,sign,cell):
                            counts['two_row']+=1
                            return True
        if level:
            for k in ([0] if level==depth else ids):
                if k in used or len(good[k])>10:continue
                kids=[clip(None,points,tuple(-v for v in q)) for q in good[k]]
                if any(set(t)==set(points) for t in kids):continue
                if all(test(t,level-1,used|{k}) for t in kids):
                    counts['section_cuts']+=1
                    return True
        return False
    return test(points,depth,set()),counts
if __name__=='__main__':
    ok,counts=proof(F(7,10))
    assert ok
    print('Balanced chamber at 7/10:',dict(counts))
