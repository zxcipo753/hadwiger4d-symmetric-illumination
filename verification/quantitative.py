"""Exact scale, counting and tube estimates for the explicit half-cube increment."""
from fractions import Fraction
from itertools import combinations, product

def verify():
    # Sharp simultaneous-row calculation in the near-axis example.
    L = Fraction(111,50)
    x = (Fraction(1,100000), Fraction(1,100000), 1, 0)
    rows = [(Fraction(11,50), -Fraction(11,50), 1, s*Fraction(39,50)) for s in (-1,1)]
    for q in rows:
        assert sum(map(abs,q))==L and max(map(abs,q))==1
        assert sum(u*v for u,v in zip(q,x))==1
        assert min(abs(q[1]+q[2]+s*q[3]) for s in (-1,1))==0
    assert abs(rows[0][2]*rows[1][3]-rows[0][3]*rows[1][2])==2*(3-L)==Fraction(39,25)
    # A balanced normal at L=5/2 has this positive separation threshold.
    norm = Fraction(5,2)
    g = norm/4
    total = norm/2
    assert (g+1/norm-1)/(4*total/(total-1)+g*norm/2)==Fraction(4,3325)
    print("Axial and swapped-face numerical examples passed.")

if __name__=="__main__":
    verify()
