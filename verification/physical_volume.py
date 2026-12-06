"""Fraction of a tetrahedron satisfying one nonnegative affine coordinate."""
from fractions import Fraction as F

def positive_part(values):
    if min(values)>=0:return F(1)
    if max(values)<=0:return F(0)
    i=next(k for k,v in enumerate(values) if v<0)
    j=next(k for k,v in enumerate(values) if v>0)
    t=-values[i]/(values[j]-values[i])
    a=list(values);a[j]=F(0)
    b=list(values);b[i]=F(0)
    return t*positive_part(a)+(1-t)*positive_part(b)
