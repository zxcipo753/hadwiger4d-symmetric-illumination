"""Homogeneity and exact minors for the continuum of axial counterexamples."""
from fractions import Fraction as F
from itertools import combinations,product
from exact_geometry import minor
from edge_mergers import AXES,dot,neg

def verify():
    rows=tuple((1,)+p for p in product((-1,1),repeat=3))
    for k,cap in enumerate((1,2,4,16),1):
        for cols in combinations(range(4),k):
            peak=max(abs(minor(r,cols)) for r in combinations(rows,k))
            exponent=k-int(0 in cols)
            assert peak<=cap and exponent>=k-1
            assert peak*F(3,8)**exponent<=1
    for s in product((-1,1),repeat=4):
        # If the leading sign is positive, the minimizing signs can be chosen independently.
        assert min(dot(r[1:],s[1:]) for r in rows)==-3
    # An affine function of t reaches its extremum on [0,1/3] at an endpoint.
    for t in (F(0),F(1,3)):
        p=(F(2,3),F(2,3),F(2,3),t)
        outside={s for s in product((-1,1),repeat=4) if abs(dot(p,s))>1}
        assert outside=={s for s in product((-1,1),repeat=4) if s[0]==s[1]==s[2]}
        assert 2-t>1 and F(2,3)+t<=1
    print("One-slab family: one exterior edge pair throughout 2 < L <= 7/3.")
    print("Axial sign-diagonal obstruction: determinant bounds through order four.")

if __name__=="__main__":
    verify()
