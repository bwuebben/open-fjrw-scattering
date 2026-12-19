"""Exact tests for the two primitive peripheral actions and the marked examples."""
from fractions import Fraction as Q
from itertools import product
from math import gcd

def mul(f,g):
    ans=[0]*(len(f)+len(g)-1)
    for i,a in enumerate(f):
        for j,b in enumerate(g):ans[i+j]+=a*b
    return ans

def power(f,k):
    v=[1]
    for _ in range(k):v=mul(v,f)
    return v

def recover(poly,w):
    j,r=divmod(len(poly)-1,w)
    assert j>0 and r==0 and poly[0]==1
    root=[1]
    for i in range(1,w+1):
        guess=power(root+[0],j)[i]
        root.append(Q(poly[i]-guess,j))
    assert power(root,j)==poly
    return root

def invariant(a,t,b1,b2):
    A=b1-Q(t*t,4)
    B=b2-Q(a*t,2)
    C=1-Q(a*a,4)
    p=B-A*A/3
    q=C-A*B/3+2*A**3/27
    return 1728*4*p**3/(4*p**3+27*q**2)

def check():
    count=0
    for U,N,e,w in [((-1,2),(-2,-1),2,3),((-1,-4),(4,-1),3,2)]:
        assert gcd(*N)==gcd(*U)==1 and sum(x*y for x,y in zip(U,N))==0
        assert w*e==6
        for mid in product(range(-3,4),repeat=w-1):
            f=[1,*mid,1]
            for j,t in product((1,2,3,4,7,10),(-2,1,Q(3,4))):
                expected=[v*t**i for i,v in enumerate(f[::-1])]
                assert recover(power(expected,j),w)==expected
                count+=1
    assert invariant(0,0,0,0)==invariant(1,0,0,0)==0
    assert invariant(0,0,1,0)==Q(-256,31)
    assert invariant(0,2,0,0)==Q(-256,23)
    print(count,"polynomial reconstructions including repeated roots, 4 marked controls")
if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    check()
