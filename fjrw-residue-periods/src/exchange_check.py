"""Check the symmetric inverse, norm and degree formulas without numerical roots."""
from fractions import Fraction as F
from itertools import product

def mul(u,v,s):
    # rational coefficient triples modulo t^3=s
    out=[F(0)]*3
    for i,a in enumerate(u):
        for j,b in enumerate(v):
            out[(i+j)%3]+=a*b*s**((i+j)//3)
    return out

def norm(u,s):
    a,b,c=u
    return a**3+b**3*s+c**3*s*s-3*a*b*c*s

def test():
    cases=0
    for u,v in product(range(-5,6),repeat=2):
        if u*v==0 or u==v:continue
        c1,c2=F(u),F(v)
        r=c1/c2
        for m,n,x,y in [
            (-1,0,c1/(r-1)**2,c1*c2/(c1-c2)),
            (-2,-1,(r-1)**2/(r*c1),(c1-c2)**3/(c1*c1*c2*c2))]:
            w=x+y
            assert w==r*x
            assert y*y*x**m*w**n==c1 and y*y*w**m*x**n==c2
            # Differentiate both normalized coefficients in x,w.
            jac=c1*c2*((m/x-2/y)*(m/w+2/y)-(n/w+2/y)*(n/x-2/y))
            assert jac*x*w/(c1*c2)==(m-n)*(m+n+2)
            cases+=1
        # Independently let A,B be target values, set t=c2, c1=t^2/A.
        A,B=c1,c2
        s=A*A*B
        h=[0,-1,F(1)/A]
        h3=mul(mul(h,h,s),h,s)
        assert (A*B)**3/norm(h,s)==(A*B)**2/(B-A)
        assert norm(h3,s)/(A*B)**6==(B-A)**3/(A*B)**3
    pairs=[(m,n) for m,n in product(range(-30,31),repeat=2)
           if m<n and abs((m-n)*(m+n+2))==1]
    assert pairs==[(-2,-1),(-1,0)]
    print(cases,'inverse and Jacobian checks,',cases//2,'pairs of cubic norms')
    print('degree-three orders up to exchange on test square:',pairs)

def period_check():
    # Compute the induced map on H1 and solve over Z using the equations
    # of the ratio and punctures. Include independent target meridians.
    samples=0
    for m,n in [(-1,0),(-2,-1)]:
        for beta in (-1,1):
            alpha=(1-beta)//2
            for a,b,d in product(range(-5,6),repeat=3):
                t=b-a
                J=beta*(d-a-alpha*t)
                X=(m+n+2)*(a+2*b-n*t-2*J)
                assert (m+n+2)*(X+t)+n*(-t)+2*(J-t)==2*a+b
                assert alpha*(-t)+beta*(J-t)==d-b
                M={(-1,1):2*a+2*b-d,(-1,-1):a+b+d,(-2,1):3*(d-a-b),(-2,-1):-3*d}[m,beta]
                assert X+J==M
                samples+=1
    print(samples,'exchanged period checks, both normal orientations')


def actual_loop_check():
    """Numerical diagnostic using moving marked positions, independent of norm formulas."""
    import cmath
    from math import pi
    examples=[(lambda t:(1,1+0.5*cmath.exp(1j*t)),[-1,3]),
              (lambda t:(cmath.exp(1j*t),2*cmath.exp(1j*t)),[3,-3]),
              (lambda t:(1,0.25*cmath.exp(1j*t)),[2,-3])]
    for loop,expected in examples:
        prev=None
        winding=[0,0]
        for k in range(1025):
            A,B=loop(k*2*pi/1024)
            vals=[1,1]
            for j in range(3):
                c2=(A*A*B)**(1/3)*cmath.exp(2j*pi*j/3)
                c1=c2*c2/A
                r=c1/c2
                for i,x in enumerate([c1/(r-1)**2,(r-1)**2/(r*c1)]):
                    vals[i]*=x*r-x
            if prev:
                for i in range(2):
                    delta=cmath.phase(vals[i]/prev[i])
                    assert abs(delta)<0.1
                    winding[i]+=delta/(2*pi)
            prev=vals
        assert all(abs(x-y)<1e-9 for x,y in zip(expected,winding)),winding
    print('Three sampled loops passed (numerical diagnostic)')

if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    test()
    period_check()
    actual_loop_check()
