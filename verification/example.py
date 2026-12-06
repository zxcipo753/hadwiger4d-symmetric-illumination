"""Rational two-candidate counterexample in the given maximum determinant frame."""
from fractions import Fraction as F

AXES = tuple(tuple(int(i == j) for i in range(4)) for j in range(4))
P = (F(4,5), F(7,10), F(5,16), F(5,16))
POINTS = ((F(901,2000), F(899,2000), 1, F(1,1000)),
          (F(449,1000), F(451,1000), -F(1,1000), 1))

def rows():
    base = list(AXES) + [P]
    w, alpha, beta, tau = F(9,20), F(1,100), F(1,200), F(1,100)
    for x, (h,d) in zip(POINTS, ((2,3),(3,2))):
        local = []
        for i in (0,1):
            for v,missing in ((F(3,5),F(3,5)-beta), (F(4,5),-F(4,5))):
                q = [0]*4
                q[i], q[1-i] = -alpha, (1-v)/w+alpha
                q[h], q[d] = v, missing
                local.append(q)
        for s in (-1,1):
            q = [tau/(2*w), tau/(2*w), 0, 0]
            q[h], q[d] = 1-tau, s*3*tau
            local.append(q)
        for q in local:
            incidence = sum(a*b for a,b in zip(q,x))
            base.append(tuple(a/incidence for a in q))
    return tuple(base)

