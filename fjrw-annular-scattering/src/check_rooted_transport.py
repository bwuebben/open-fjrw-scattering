"""Exact checks of Proposition 3.3, Theorem 5.1, the forward signs and Theorem 7.7.

All deck and cut actions below use character pullbacks.  The function
map along an admissible path in Sections 6 and 7 uses the inverse.
"""
import sympy as S

x,y,t,g = S.symbols('x y t g', nonzero=True)
k = S.Matrix([1,1])
K = S.Matrix([[-1,2],[-10,19]])
assert K.det() == 1 and K.trace() == 18 and K*k == S.Matrix([1,9])
assert all((K**j)*k != k for j in range(1,25))


def z(q):
    return x**q[0]*y**q[1]


def bracket(f,h):
    return S.expand(S.diff(f,y)*S.diff(h,x)-S.diff(f,x)*S.diff(h,y))


a = z(k-K*k)
assert a == y**-8 and bracket(1,x) == 0
assert bracket(a,a*z(K[:,0])) == 8*x**-2*y**-27
# The discrepancy is first order. The principal part transforms correctly.
for f,h in [(x,y),(x**-2*y**3,x**3*y),(1,x)]:
    def pull(F):
        return F if isinstance(F,int) else F.subs(
            {x:z(K[:,0]),y:z(K[:,1])}, simultaneous=True)
    assert S.cancel(a*bracket(pull(f),pull(h))-pull(bracket(f,h))) == 0

# Verify the centralizer argument on the coordinate functions.
X = lambda f: bracket(x**2*y,f)
Y = lambda f: bracket(x*y**2,f)
assert (X(x)*Y(y)-X(y)*Y(x))/(x*y) == 3*x*y
for f in (x,y):
    assert S.expand(X(Y(f))-Y(X(f))+2*(y*X(f)+x*Y(f))) == 0

# u, N, epsilon and the degree of the Kummer root in cut order.
for u0,N0,eps,d in [((3,1),(1,-3),1,2),((1,-1),(-1,-1),1,4),
                     ((5,3),(-3,5),-1,4),((1,3),(-3,1),-1,2)]:
    u,N = S.Matrix(u0),S.Matrix(N0)
    H = S.eye(2)-eps*u*N.T
    assert N.dot(u) == 0 and H.det() == 1
    multiplier = z(k-H*k)*g**(-N.dot(k))
    f = 1+t if d==2 else 1+S.Symbol('rho')*t+t*t
    assert S.diff((f/t**(d//2))**(-S.Rational(N.dot(k),d)),t) != 0
    assert multiplier == g**(-N.dot(k))*z(2*eps*u)**(N.dot(k)//2)
    if u0 == (1,-1):
        assert multiplier == g**2*y**2/x**2
    # With the same incident root on an immediately reversed edge.
    assert H.inv() == S.eye(2)+eps*u*N.T
    for m in (k,S.Matrix([2,-3])):
        assert N.dot(H*m)==N.dot(m)
        assert g**N.dot(m)*g**(-N.dot(H*m)) == 1

# The toric divisor at the marked left facet and the lifted A transition.
F = S.Matrix([[1,-1],[0,-2]])/4
assert F.T*S.Matrix([0,2]) == S.Matrix([0,-1])
w = S.Symbol('w')
assert S.cancel((x**3/w)**2/(1+x**6/w**2)-1/(1+x**-6*w**2)) == 0
u,N = S.Matrix([3,1]),S.Matrix([1,-3])
H = S.eye(2)-u*N.T
for p in range(-8,9):
    for m in (k,K*k,S.Matrix([-5,3])):
        # In the forward map the exponent is H^(-p)m. The roots have order -1.
        assert -(H**(-p)*m)[1] + p*N.dot(m) == -m[1]

# The C arc uses the incident radicand and the same root in reverse.
u,N,eps = S.Matrix([1,3]),S.Matrix([-3,1]),-1
H = S.eye(2)-eps*u*N.T
assert K.inv()*H*(2*eps*u) == K.inv()*(2*eps*u)
for m in (k,S.Matrix([2,-3]),2*eps*u):
    incident = K.inv()*H*m
    assert H.inv()*K*incident == m
    assert N.dot(K*incident) == N.dot(m)
for G in (K,K.inv(),H,H.inv(),K.inv()*H,H.inv()*K):
    assert all(int(i)%4==1 for i in k.T*G)
    assert N.dot(G*(2*eps*u))%8==0

# Truncate the singleton tower, including the admissible torus multiple.
# The first label has twist (0,0), the second has twist (1,2).
def critical(data, a, b):
    i,j,d = map(sum,zip(*data))
    return min(a,b)>=0 and (a-i)%4==(b-j)%4==0 and a+b==i+j+4*(d-len(data))


for d in range(1,21):
    a = 4*(d-1)
    assert critical([(0,0,d)],a,0)
    assert critical([(0,0,d),(1,2,1)],a+1,2)
    assert bracket(x**(a+1)*y,x**2*y**3)==(2-3*(a+1))*x**(a+2)*y**3
    if d>1:
        assert (K*S.Matrix([a,0]))[0]<0

# Larger balanced profiles.
for i in range(13):
    for j in range(13):
        if i+j == 0:
            continue
        b = 4+i+j-(i % 4)
        while b>=4:
            a = 4+i+j-b
            h = x**(a+1)*y**(b-3)
            assert (a%4,b%4) == (i%4,j%4)
            assert bracket(h,x**4+y**4) == S.expand(
                -4*(a+1)*x**a*y**b+4*(b-3)*x**(a+4)*y**(b-4))
            b -= 4
        assert b == j%4

# The adjacent gluing computation, in order (y-side,x-side).
for r,s in [(3,7),(4,4),(5,5),(6,3)]:
    for i in range(1,7):
        for j in range(1,7):
            for size in (1,2,3):
                forward = ((-1)**(j-1)*s*i,(-1)**j*r*j)
                printed = ((-1)**j*s*i,(-1)**(j+1)*r*j)
                assert tuple(-v for v in printed) == forward
                action = (-1)**(size+j-1)*bracket(x**i*y**j,x**r+y**s)
                assert S.expand(action-(-1)**(size-1)*x**(i-1)*y**(j-1)*
                                (forward[0]*y**s+forward[1]*x**r)) == 0
print('PASS: core, first-order obstruction, four cut multipliers, facet poles, forward signs.')
