"""Independent exact checks for integral periods and frame covers. Standard library."""
from functools import cache
from itertools import product
from math import gcd
from fractions import Fraction

def formula(a,b):
    if max(a,b)>2*min(a,b)+1:
        return 0
    if a+b==1:
        return 1
    f=3 if (a+b)%3==2 else 1
    p,q=2*b+2-a,2*a+2-b
    ea,eb=2-a%2,2-b%2
    assert p%(ea*f)==q%(eb*f)==0
    return 2**(a//2+b//2)*3**((a+b+1)//3)*gcd(p//(ea*f), q//(eb*f))

@cache
def split(a,b):
    if a+b==1:
        return 1
    return gcd(*(((1+i)*(1+b-j)-(1+j)*(1+a-i))*split(i,j)*split(a-i,b-j)
                 for i in range(a+1) for j in range(b+1) if 0<i+j<a+b))

def integer_test():
    prev=[1,1]
    total=dominant=0
    for n in range(2,501):
        curr=[0]*(n+1)
        for a in range(1,n):
            b=n-a
            curr[a]=gcd((2*b+2-a)*prev[a-1],(2*a+2-b)*prev[a])
            assert curr[a]==formula(a,b)
            total+=1
            dominant+=bool(curr[a])
            if n<=50:
                assert curr[a]==split(a,b)
        prev=curr
    print('Jacobi checks through n=500:',total,'mixed pairs,',dominant,'nonzero')
    print('All root splits through n=50:',49*50//2)
    for b in range(1,166):
        assert formula(2*b,b)==formula(2*b+1,b)==6**b*2**(b//2)
    for a,b,N in [(1,1,3),(2,1,6),(3,1,6),(4,1,0),(2,2,24),
                  (3,2,144),(3,3,720),(4,4,48384)]:
        g=formula(a,b)
        assert (g and not N%g) or g==N==0
        print(f'({a},{b}) gcd={g}, IV N={N}, ratio={N//g if g else "undefined"}')

def det(A):
    """Exact fraction-free elimination."""
    A=[row[:] for row in A]
    prev=sign=1
    for i in range(len(A)-1):
        j=next((j for j in range(i,len(A)) if A[j][i]),None)
        if j is None:return 0
        if j!=i:
            A[i],A[j]=A[j],A[i]
            sign*=-1
        for j in range(i+1,len(A)):
            for k in range(i+1,len(A)):
                num=A[i][i]*A[j][k]-A[i][k]*A[j][i]
                assert num%prev==0
                A[j][k]=num//prev
        prev=A[i][i]
    return sign*A[-1][-1]

def tori_test():
    # Dual tori from successively adding the i-th mark very close to
    # its parent j<i. Winding of the difference of two points comes
    # from the earliest (largest scale) edge on their unique path.
    tested=0
    for n in range(2,9):
        for a in range(1,n):
            labels=['p']*a+['q']*(n-a)
            g=0
            for parent in product(*(range(i) for i in range(1,n))):
                paths=[set()]
                for i,j in enumerate(parent,1):
                    paths.append(paths[j]|{i})
                rows=[]
                for i,s in enumerate(labels):
                    row=([-1,2] if s=='p' else [2,-1])+[0]*(n-2)
                    for j,t in enumerate(labels):
                        if i==j:continue
                        edge=min(paths[i]^paths[j])
                        if edge>=2:row[edge]+=2 if s!=t else -1
                    rows.append(row)
                g=gcd(g,det(rows))
                tested+=1
            assert g==formula(a,n-a),(a,n-a,g)
    print('Direct angular determinants on basis tori through n=8:',tested)

def frame_test():
    count=0
    for h1,h2,d1,d2 in product(range(-3,4),repeat=4):
        k=h1*d2-h2*d1
        if not k:continue
        # Direct inverse of target map on x,y, with ordinary second residue.
        mat=[[2*h2-h1,2*d2-d1],[2*h1-h2,2*d1-d2]]
        assert det(mat)==-3*k
        for a,b in product(range(-3,4),repeat=2):
            wy=Fraction(mat[0][0]*b-mat[1][0]*a,det(mat))
            M=(2*h1-h2)*a+(h1-2*h2)*b
            assert 3*k*wy==M
            assert -8*Fraction(3,4)*wy==Fraction(-2*M,k)
            count+=1
    print('Signed angular tests including both determinant signs:',count)

if __name__=='__main__':
    if not __debug__:raise SystemExit('Assertions must be enabled')
    integer_test()
    tori_test()
    frame_test()
