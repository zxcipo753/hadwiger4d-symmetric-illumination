"""Independent Bernstein checks for the counterexample family 0 < t <= 1/100.
Polynomials are stored in increasing powers. Every asserted strict inequality
allows equality at t=0, and includes the right endpoint.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import comb, factorial, lcm

ZERO=(0,)
ONE=(1,)
T=(0,1)
SQUARE=(0,0,1)


def trim(a):
    a=list(a)
    while len(a)>1 and a[-1]==0:
        a.pop()
    return tuple(a)


def plus(a,b):
    size=max(len(a),len(b))
    return trim(tuple(x+y for x,y in zip(a+(0,)*(size-len(a)),b+(0,)*(size-len(b)))))


def scale(c,a):
    return trim(tuple(c*x for x in a))


def minus(a,b):
    return plus(a,scale(-1,b))


def times(a,b):
    values=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            values[i+j]+=x*y
    return trim(values)


def poly_sum(terms):
    ans=ZERO
    for v in terms:
        ans=plus(ans,v)
    return ans


def poly_dot(a,b):
    return poly_sum(times(x,y) for x,y in zip(a,b))


@lru_cache(None)
def weights(degree):
    return tuple(tuple(factorial(i)*factorial(degree-i)*comb(k,i)*100**(degree-i)
                       for i in range(k+1)) for k in range(degree+1))


def positive(poly,strict=True):
    # degree! * 100**degree times the Bernstein coefficients of poly(s/100).
    entries=[sum(x*k for x,k in zip(poly,row)) for row in weights(len(poly)-1)]
    return min(entries)>=0 and (entries[-1]>0 or not strict)


def inputs():
    w=(F(1,2),-1)
    p=((F(4,5),),(F(7,10),),(F(1,4),1,1),(F(1,4),1,-1))
    X=(plus(w,SQUARE),minus(w,SQUARE),ONE,SQUARE)
    Y=(minus(w,scale(2,SQUARE)),plus(w,scale(2,SQUARE)),scale(-2,SQUARE),ONE)
    axes=[tuple(ONE if i==j else ZERO for i in range(4)) for j in range(4)]
    out=[(a,ONE) for a in axes]+[(p,ONE)]
    for point,(h,d) in zip((X,Y),((2,3),(3,2))):
        local=[]
        for i in (0,1):
            for v,m in ((F(3,5),(F(3,5),F(-1,20))),(F(4,5),(F(-4,5),))):
                # Multiply the raw row by positive w; this clears 1/w before normalising.
                q=[ZERO]*4
                q[i]=scale(F(-1,10),times(T,w))
                q[1-i]=minus((1-v,),q[i])
                q[h],q[d]=scale(v,w),times(m,w)
                local.append(q)
        for sign in (-1,1):
            q=[scale(F(1,20),T),scale(F(1,20),T),ZERO,ZERO]
            q[h],q[d]=times((1,F(-1,10)),w),scale(sign*F(3,10),times(T,w))
            local.append(q)
        out.extend((tuple(q),poly_dot(q,point)) for q in local)
    integer=[]
    for q,den in out:
        mul=lcm(*(F(c).denominator for a in (*q,den) for c in a))
        convert=lambda a:tuple(int(c*mul) for c in a)
        integer.append((tuple(map(convert,q)),convert(den)))
    return integer,(X,Y)


def check():
    data,points=inputs()
    signs=list(product((-1,1),repeat=4))
    edges=[b for b in product((-1,0,1),repeat=4) if b.count(0)==1]
    L=(2,2)
    norms=[]
    for n,(q,den) in enumerate(data):
        assert positive(den)
        for s in signs:
            projection=poly_sum(scale(v,a) for v,a in zip(s,q))
            if n!=4:
                assert positive(minus(times(L,den),projection)),(n,s)
            q0=[F(a[0],den[0]) for a in q]
            drift=minus(scale(F(1,45),den),
                        minus(projection,scale(sum(a*b for a,b in zip(s,q0)),den)))
            assert positive(drift),(n,s,"drift")
        if n>=4:
            for a in q:
                assert positive(plus(den,a)) and positive(minus(den,a))
        norms.append(tuple(F(a[0],den[0]) for a in q))
    # Candidate membership, coefficient order, and uniqueness of the point order.
    p,den=data[4]
    assert poly_sum(p)==times(L,den)
    assert all(positive(minus(a,b)) for a,b in zip(p,p[1:]))
    for k,a in enumerate(p):
        gap=minus(times(minus(L,ONE),den),scale(2,a))
        assert positive(gap if k>=2 else scale(-1,gap))
    for owner,(x,h,d) in enumerate(zip(points,(2,3),(3,2))):
        expected={h,*range(5+owner*6,11+owner*6)}
        for k,(q,den) in enumerate(data):
            value=poly_dot(q,x)
            assert positive(plus(den,value))
            if k in expected:
                assert minus(den,value)==ZERO
            else:
                assert positive(minus(den,value))
        a=tuple(int(i!=d) for i in range(4))
        for b in edges:
            dots=[poly_sum(scale(s,z) for s,z in zip(b,data[j][0])) for j in expected]
            if b==a:
                assert all(positive(v) for v in dots)
            else:
                assert any(positive(scale(-1,v)) for v in dots),(owner,b)
    # Laplace expansion along the first two rows, with cached complementary minors.
    cols=tuple(combinations(range(4),2))
    minors={}
    for i,j in combinations(range(len(data)),2):
        a,b=data[i][0],data[j][0]
        for c,d in cols:
            minors[i,j,c,d]=minus(times(a[c],b[d]),times(a[d],b[c]))
    baseline_equal=0
    for i,j,k,l in combinations(range(len(data)),4):
        determinant=poly_sum(scale((-1)**(1+a+b),times(minors[i,j,a,b],minors[k,l,c,d]))
                             for (a,b),(c,d) in zip(cols,reversed(cols)))
        volume=times(times(data[i][1],data[j][1]),times(data[k][1],data[l][1]))
        baseline_equal+=abs(determinant[0])==volume[0]
        if (i,j,k,l)==(0,1,2,3):
            assert determinant==volume
        else:
            assert positive(plus(volume,determinant)) and positive(minus(volume,determinant)),(i,j,k,l)
    assert baseline_equal==9
    print("Parametric counterexamples: 2 < L <= 101/50; exact Bernstein frame, face and drift tests.")
    return list(dict.fromkeys(norms))
