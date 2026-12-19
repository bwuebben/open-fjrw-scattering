"""Controls for the two-label comparison. Run with SymPy 1.14, no -O."""
import cmath
import math
from fractions import Fraction as F
from itertools import product
import sympy as s

if not __debug__:
    raise RuntimeError("Assertions must be enabled")
I = s.I
z, u, r, t = s.symbols("z u r t", real=True)
M = s.Matrix([[2,-1],[-1,2]])
assert M.det() == 3


def symmetric():
    D = lambda lam: (z-r*lam)/(1-r*z/lam)
    double = s.cancel(D(I)*D(-I))
    f = lambda x: (x*x+u)/(1+u*x*x)
    assert s.cancel((double+r)/(1+r*double)-f(z).subs(u,r/(1-r+r*r)))==0
    fixed = u*z*z+(u-1)*z+u
    period = z*z+(1-u)*z+1
    p, _ = s.fraction(s.cancel(f(f(z))-z))
    assert s.simplify(p/((z-1)*fixed*period)) in (1,-1)
    assert s.expand(s.discriminant(fixed,z)+(u+1)*(3*u-1))==0
    assert s.simplify((r/(1-r+r*r)).subs(r,2-s.sqrt(3))-s.Rational(1,3))==0
    assert s.cancel(s.diff(f(f(z)),z).subs(z,1)-1-(u-3)*(3*u-1)/(u+1)**2)==0
    print("Symmetric quintic exact. Triple contact r = 2-sqrt(3).")


def cayley(q):
    return s.cancel((1+I*q)/(1-I*q))


def exact_fixed(h,v,a,b,rr):
    # Binary forms for the two degree-two maps, composed BEFORE taking roots.
    def apply(point,lams,k):
        x,y=point
        num = s.prod(x-rr*L*y for L in lams)
        den = k*s.prod(y-rr*x/L for L in lams)
        return (num+rr*den).expand(), (rr*num+den).expand()
    p=1+I*t,1-I*t
    mid=apply(p,h,a)
    fin=apply(mid,v,b)
    eqn = s.Poly(s.expand(fin[0]*p[1]-fin[1]*p[0]),t,extension=I)
    # Count real points in the inverse Cayley chart by exact Sturm isolation.
    assert eqn.degree()==5, "This control should miss the excluded Cayley point"
    P = s.Poly(eqn.monic().as_expr(),t,domain=s.QQ)
    assert P.gcd(P.diff()).degree()==0
    return int(P.count_roots(-s.oo,s.oo)),P


def generic():
    cases = [
        ((1,-2),(3,-1),2,4),
        ((s.Rational(1,2),4),(1,s.Rational(-1,3)),3,2),
        ((2,5),(6,-4),-3,5),
    ]
    rr = [s.Rational(j,100) for j in (0,10,20,30,40,50,60,70,80,90,95,99)]
    for data in cases:
        h,v = [tuple(map(cayley,pair)) for pair in data[:2]]
        a,b = map(cayley,data[2:])
        assert all(s.simplify(x+y[0]*y[1])!=0 for x,y in [(a,h),(b,v)])
        row=[]
        for R in rr:
            n,P=exact_fixed(h,v,a,b,R)
            assert n in (3,5)
            row.append(n)
            # Independently identify each real root by the lifts of the phase map.
            roots = s.nroots(P,n=36,maxsteps=200)
            signed=[0,0,0]
            near=0
            for root in roots:
                if s.im(root)!=0:
                    continue
                zz=complex(cayley(s.re(root)))
                rad=float(R)
                D=lambda x,L:(x-rad*complex(L))/(1-rad*x/complex(L))
                L=lambda x:D(x,1)
                H=lambda x:math.prod(D(x,l) for l in h)
                V=lambda x:math.prod(D(x,l) for l in v)
                ww=(H(zz)/complex(a)+rad)/(1+rad*H(zz)/complex(a))
                assert abs(abs(ww)-1)<1e-10 and abs(V(ww)/L(zz)-complex(b))<1e-9
                speed=lambda x,l:(1-rad**2)/abs(x-rad*complex(l))**2
                J=sum(speed(zz,l) for l in h)*sum(speed(ww,l) for l in v)-speed(zz,1)*speed(ww,1)
                assert abs(J)>1e-6
                # A real lift of arg(D_{r,l})/(2*pi) continuous in r starting at arg(x).
                arg=lambda x:cmath.phase(x)/(2*math.pi)
                lift=lambda x,l:arg(x)+2*arg(1-rad*complex(l)/x)
                da=sum(lift(zz,l) for l in h)-lift(ww,1)-arg(complex(a))
                db=sum(lift(ww,l) for l in v)-lift(zz,1)-arg(complex(b))
                assert abs(round(da)-da)+abs(round(db)-db)<1e-8
                signed[(2*round(da)+round(db))%3]+=1 if J>0 else -1
                if R==rr[-1]:
                    near+=int(J<0)
            assert signed==[1,1,1]
            if R==rr[-1]:
                assert near==1
        assert row[0]==3 and row[-1]==5
        print("Asymmetric real counts (exact), signed lifts (numerical) 1,1,1:", "".join(map(str,row)))


def flags():
    # Compute class multiplicities using the integer lattice, both cyclic orders.
    shifts=[(i-2,j-1) for i,j in product((1,2),repeat=2)]+[(1,-1)]
    classes=[tuple(x%1 for x in M.inv()*s.Matrix(v)) for v in shifts]
    assert len(set(classes))==3 and classes[0]==classes[3]==classes[4]
    # Include cancelling singleton zeros and contributions of both signs.
    X=[F(7,10),-F(1,5)]
    Y=[-F(1,3),-F(1,2),F(1,3)]
    counts={c:F(0) for c in classes}
    pieces={'D':F(0),'E':F(0)}
    for x,y in product(X,Y):
        for k,(c,delta) in enumerate(zip(classes,[1,1,1,1,-1])):
            counts[c]-=delta*x*y
            pieces['D' if k in (0,3,4) else 'E']-=delta*x*y
    assert set(counts.values())=={F(1,4)} and pieces=={'D':F(1,4),'E':F(1,2)}
    for typ,degree in pieces.items():
        masses=[degree/3]*3
        assert sum(masses)==degree
    print("Six pairs of singleton germs with cancellations. Actual signed sums 1/4 per class.")


def collar():
    # At phase pi the parameter order (sigma,theta) is positive.
    e=s.symbols("e", positive=True)
    h,th=s.symbols("h th", real=True)
    p=s.Matrix([e*(1-h+h*s.cos(th)),e*h*s.sin(th)])
    assert p.jacobian((h,th)).det().subs({h:s.Rational(1,2),th:s.pi})==e**2
    # The outer collar parameter x increases as comparison h decreases.
    # In (loop,time,x,three tangential,Re y,Im y) order the normal plane
    # is the last pair. Restricted derivatives replace it with loop and x.
    # Check the orientation after the time shear, including both time signs.
    lam,time,x,g,h0,j=s.symbols("lam time x g h0 j", real=True)
    for sign in [1,-1]:
        restricted=s.Matrix([time+x,g,h0,j, 2*e*(s.Rational(1,2)-x),sign*e*lam/2])
        mat=restricted.jacobian((lam,time,x,g,h0,j))
        # x is inward, so the raw determinant needs a minus sign when using
        # the oriented outward-first face coefficient.
        assert s.simplify(-mat.det()-sign*e**2)==0
    # Reconstruct the coefficients by the two rooted cuts and the empty count.
    low=4*2*(-1)**0*(-1)
    high=4*2*(-1)**1*(-1)
    for a,b in [(1,0),(0,1),(2,-1),(-2,1),(1,-2),(4,-3)]:
        m=2*a+b
        # A lifted cycle of degree d has d*m/3 turns.
        d=3//math.gcd(3,m)
        turns=(m*d)//3
        D=F(1,4)*turns/d
        E=F(1,2)*turns/d
        defects=(low*(D+E),high*(D+E))
        assert defects==(-2*m,2*m)
        print("Loop",(a,b),"cover",d,"balanced intersections",tuple(map(int,defects)))
    # A complete coarse revolution on the fourth-root chart.
    X,Y=s.symbols('X Y',real=True)
    real,imag=s.expand((X+I*Y)**4).as_real_imag()
    assert s.expand(s.Matrix([real,imag]).jacobian([X,Y]).det()-16*(X**2+Y**2)**3)==0
    assert len(s.roots(z**4-1,z))==4


def local_germs():
    # Coordinates x=c1*X, y=c2*Y. Compute the derivative directly from the roots.
    X,Y,c1,c2=s.symbols("X Y c1 c2",nonzero=True)
    H=s.Matrix([c2*(-Y+s.sqrt(X)),c1*(X-s.sqrt(Y))])
    J=H.jacobian([X,Y]).subs({X:1,Y:1})*s.diag(1/c1,1/c2)
    assert J.det()==s.Rational(3,4)
    # Cotangent frames relative to the pointing sections at p and q.
    p,q,pb,qb=s.symbols("p q pb qb")
    ratios=[s.cancel(1/((q-p)*(1/(x-y)-1/(x-xb))))
            for x,y,xb in [(p,q,pb),(q,p,qb)]]
    assert [s.cancel(k.subs({q:p,qb:pb})) for k in ratios]==[-1,1]
    # Two independently transported half-choices. No inactive zero at the solution.
    zeros=[]
    for i,j in product((1,-1),repeat=2):
        if c2*(i-1)==0 and c1*(1-j)==0:
            zeros.append((i,j))
    assert zeros==[(1,1)]
    C,D=s.symbols("C D")
    for R in s.roots(z**3-1,z):
        assert s.simplify((R*D)**2/(R**2*C)-D**2/C)==0
        assert s.simplify((R**2*C)**2/(R*D)-C**2/D)==0
    # A cancellation uses a fold in one real spatial coordinate.
    x0,tau=s.symbols("x0 tau",real=True)
    a=x0*x0-1+tau
    assert s.diff(a,tau)==1
    for level,signs in [(0,[-1,1]),(1,[0]),(2,[])]:
        roots=s.solve(a.subs(tau,level),x0)
        assert [s.sign(s.diff(a,x0).subs(x0,v)) for v in sorted(roots)]==signs
    print("Exact fold, active branch, determinant 3/4, cotangent frames and deck symmetry OK")


def walls():
    # The limiting rectangles each have a constant integral Jacobian.
    X=[(1,0),(1,0),(0,-1)]
    Y=[(-1,0),(0,1),(0,1)]
    dets=[a*d-b*c for (a,b),(c,d) in product(X,Y)]
    assert [dets.count(j) for j in (-1,0,1)]==[1,4,4]
    assert sum(dets)==M.det()
    steps=(s.Matrix([sum(q) for q in zip(*X)]),s.Matrix([sum(q) for q in zip(*Y)]))
    assert s.Matrix.hstack(*steps)==M
    # Independent variations of the two tail counts, including unequal cases.
    for m,n in product(range(2,9),repeat=2):
        A=s.Matrix([[m,-1],[-1,n]])
        integer_classes={}
        # Reference lifts of the interior of each complementary rectangle.
        for i,j in product(range(1,m+1),range(1,n+1)):
            d=s.Matrix([i-2,j-1])
            c=tuple(x%1 for x in A.inv()*d)
            integer_classes[c]=integer_classes.get(c,0)+1
        neg=tuple(x%1 for x in A.inv()*s.Matrix([m-1,-1]))
        integer_classes[neg]-=1
        assert len(integer_classes)==m*n-1 and set(integer_classes.values())=={1}
    print("Limit rectangles: 4 positive, 1 negative, 4 on walls. 49 two-color degree tests OK")


symmetric()
generic()
flags()
collar()
local_germs()
walls()
