"""Rational interval proof for the three-row-minor test in a given parameter cell."""
from fractions import Fraction as F
from math import isqrt
from itertools import product

def verify_identity():
    # Both sides are multiaffine in the seven variables, so the Boolean cube
    # determines the entire polynomial identity after clearing S_plus+S_minus.
    for u,v,g,a,b,s,t in product((0,1),repeat=7):
        direct=u*((s-a)*(-t)-s*(t-b))-v*(a*(-t)-s*b)+g*(a*(t-b)-(s-a)*b)
        expanded=(u+v+g)*(t*a+s*b)-2*u*s*t-2*g*s*b
        assert direct==expanded


def excluded(cell,depth=16):
    u,v,w,g=(min(p[i] for p in cell) for i in range(4))
    u1,v1,w1,g1=(max(p[i] for p in cell) for i in range(4))
    assert all(sum(p)>3 for p in cell)
    c=max((1-a)/(b+d-e) for a,b,d,e in cell)
    assert 0<=c<1
    if not c:return True
    low=max(-1,(1-3*c/2)/(1-c))
    def clear(x,y,s,t):
        if x>=0 and 2*x*s>1:return True
        diff=x-t
        if (v if x>=0 else v1)*x+(u if diff>=0 else u1)*diff>1:return True
        up=(1-(w if diff>=0 else w1)*diff)/v
        if up<0:return True
        up=min(up,1,1/(2*s) if s else 1)
        if (1-c)*y+c*(t+up)<1:return True
        if s and x>0:
            disc=1-2*x*s
            if disc<0:return True
            scale=2**22
            sq=F(isqrt((disc.numerator*scale*scale)//disc.denominator)+1,scale)
            cap=min(1-s/2,(1+sq)/2,(1+s)/2)
            if (u+v+g)*x>2*cap+2*cap*(1-cap)/s:return True
        return False
    def visit(x,y,s,t,k):
        if clear(x,y,s,t):return True
        if k==depth:return False
        if y-x>t-s:
            mid=(x+y)/2
            return visit(x,mid,s,t,k+1) and visit(mid,y,s,t,k+1)
        mid=(s+t)/2
        return visit(x,y,s,mid,k+1) and visit(x,y,mid,t,k+1)
    return visit(F(low),F(1),F(0),F(1),0)
