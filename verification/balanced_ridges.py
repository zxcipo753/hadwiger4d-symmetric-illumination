"""Replay the symmetric triangular section for the balanced-normal criteria."""
from fractions import Fraction as F
import json
from pathlib import Path
from merger_band import EDGES,PolarSection,chamber,clip,inequalities,inhabited,value
from paired_sections import Section,determinant_test,feasible_vertex

def verify():
    data=json.loads(Path(__file__).with_name('balanced_ridges.json').read_text())
    assert set(data)=={'25/36;4','17/25;57/20','2/3;11/4','33/50;27/10'}
    for key,node in data.items():
        r,cap=map(F,key.split(';'));assert 2*r>1
        cell=[(r,)*4];order=(0,1,2,3)
        pts,strict=chamber(cell,order,order,True)
        plane=(r.numerator,)*4+(r.denominator,)
        face={v:act|{(1,0,0,0,1),plane} for v,act in pts.items() if v[0]==v[4] and value(plane,v)==0}
        pp=PolarSection(cell[0],cap)
        lines=[(1,1,1,1)]+[b for b in EDGES if next(v for v in b if v)>0 and min(b)<0]
        S=[Section(pp,inequalities(cell[0],cap),b) for b in lines]
        def visit(X,branch):
            if not inhabited(X,strict):return
            if isinstance(branch,int):
                assert 0<=branch<len(S) and not any(feasible_vertex(q,X,strict) for q in S[branch].vertices)
            elif isinstance(branch,list):
                j,k,n,s=branch;assert j!=k and 0<=n<6
                assert determinant_test(S[j].caps(X,strict),S[k].caps(X,strict),n,s,cell)
            else:
                j=branch['section'];kids=dict(branch['branches'])
                assert len(kids)==len(branch['branches'])
                assert set(kids)=={k for k,q in enumerate(S[j].vertices) if feasible_vertex(q,X,strict)}
                for k,part in kids.items():visit(clip(None,X,tuple(-s for s in S[j].vertices[k])),part)
        visit(face,node)
        print('Symmetric triangle',r,cap,flush=True)
    assert 5-1/F(25,36)==F(89,25)
if __name__=='__main__':verify()
