"""Two specified nonincident exterior edge pairs can be incompatible on a whole interval."""
from fractions import Fraction as F
from itertools import combinations,permutations,product
from family import plus,minus,scale,times,poly_sum,positive
from edge_mergers import AXES,EDGES,dot,neg
from instances import slabs

def parity(p):
    return (-1)**sum(a>b for i,a in enumerate(p) for b in p[i+1:])

def certify():
    # The polynomial library checks on 0<t<=1/100. Set eta=10t.
    eta=(0,10)
    z=(F(1,2),-1)
    v=(1,-1)
    p=((F(9,10),),(F(41,100),),(F(41,100),),(F(7,25),10))
    rows=[tuple((F(a),) for a in e) for e in AXES]
    for s in (-1,1):
        rows.append(p[:2]+(scale(s,p[2]),p[3]))
        for k in (-1,1): rows.append((eta,z,scale(s,z),scale(k,v)))
    assert len(rows)==10
    for ids in combinations(range(10),4):
        terms=[]
        for o in permutations(range(4)):
            val=(parity(o),)
            for j in range(4):val=times(val,rows[ids[j]][o[j]])
            terms.append(val)
        det=poly_sum(terms)
        if ids==(0,1,2,3):assert det==(1,)
        else:assert positive(minus((1,),det)) and positive(plus((1,),det)),(ids,det)
    for s in (-1,1):
        x=(F(1,5),1,s,0)
        a=(1,1,s,0)
        active=[]
        for row in rows:
            for oriented in (row,tuple(scale(-1,u) for u in row)):
                g=minus((1,),poly_sum(scale(xx,b) for xx,b in zip(x,oriented)))
                assert g==(0,) or positive(g)
                if g==(0,):active.append(oriented)
        for b in EDGES:
            projs=[poly_sum(scale(h,v) for h,v in zip(b,q)) for q in active]
            if b==a:assert all(positive(u) for u in projs)
            else:assert any(u==(0,) or positive(scale(-1,u)) for u in projs)
        assert positive(minus(minus(poly_sum(p[:3]),p[3]),(1,)))
    return tuple(tuple(sum(c*F(1,100)**k for k,c in enumerate(a)) for a in row) for row in rows)

if __name__=="__main__":
    certify()
    print("Incompatible prescribed exterior pairs for every 2 < L <= 21/10.")
