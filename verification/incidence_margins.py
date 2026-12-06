"""Check all quantitative constants for the strengthened tube estimates."""
from fractions import Fraction as F

def verify():
    for seven,R in ((False,F(1,512)),(False,F(1,512*36)),(True,F(1,512))):
        a=R/32;eta=7*a*a/16;g=R/36
        rho=F(1,4*10**10) if seven else F(1,10**14)
        theta=rho/36;nu=rho/4
        tau=theta*rho/36 if seven else theta*rho*rho/20
        eps=F(1,10**(26 if seven else 47));h=2*theta+tau
        assert 0<eps<=tau/32 and tau<F(1,16)
        assert 4*tau+eps/2<=theta/10
        assert (1-eta)**2+(15*a/16)**2>1
        assert (1-g)*(1-eta+15*a/16)>1 and a/112>eta+6*h
        assert 2*(1-h)*(1-g)-2*g>1
        assert rho<eta/2 and max(rho,g)<R/2
        assert R/4-rho>=a and 65*a/64-rho>=a
        assert F(1,2)-7*R>eta/8
        assert R/4-F(15,2)*65*a/64-7*eta/2>eta/8
        assert min(R/4,65*a/64)/2-7*eta/2>eta/8
        assert F(168,5)*theta<rho
        d=theta/4 if seven else theta*rho/2
        assert F(41,5)*tau*(1+1/d)<rho
        assert 1-8*theta>rho and 1-5*tau>rho
        assert 256*nu<=eta and 256*nu<R
        assert nu>2*(2*theta+tau)+eps/2
        assert F(1,128)-256*nu>a and F(1,32)-768*nu>3*a
        assert theta*(eta/8-7*rho)>4*tau+eps+(0 if seven else 2*theta*rho)
        print('Tube margin',7 if seven else 6,'lines, R =',R, 'increment 10^-'+str(26 if seven else 47))
if __name__=='__main__':verify()
