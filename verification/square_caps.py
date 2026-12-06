"""Check the four fixed supplementary lines and their uniform incidence margins."""
from fractions import Fraction as F
from itertools import combinations,product

def verify():
    eps=F(1,24);h=2*eps;boost=F(9,10)
    assert F(1,4)-(2+boost)*h==F(1,120)
    assert boost/4-eps-(2+boost)*F(3,4)*h==F(1,480)
    signs=[tuple(-1 if j<i else 1 for j in range(4)) for i in range(4)]
    for (i,j),s in product(combinations(range(4),2),(-1,1)):
        assert sum(signs[k][i]*signs[k][j]==s for k in (i,j))==1
    eps=F(1,320);h=4*eps
    assert 2*(1-2*eps)>F(7,4) and 1-2*eps>F(3,4)
    assert F(1,4)-3*h/2-F(9,40)==F(1,160)
    assert F(1,6)-(F(7,4)-F(1,6))/10==F(1,120)
    assert 1-F(1,6)-7*h/4>0
    assert -F(9,10)*7*h/(4*(1-2*eps))+(F(1,4)-7*h/2)/10>0
    print('One exceptional axis: six lines, increment 1/320.')
    print('Square centres: four fixed lines, twelve signed supports, margins 1/120 and 1/480.')
if __name__=='__main__':verify()
