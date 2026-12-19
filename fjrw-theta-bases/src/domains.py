"""Exact enumeration for the twelve monomial seams, without external modules.

A product uses pullbacks in written path order. R denotes the sector next
to W after the first positive half-wall. Both assignments of banks can be
run. The CSV uses source W, target R in the increasing-index direction.
"""
from collections import Counter
from itertools import combinations, product
from fractions import Fraction
from pathlib import Path
import csv

I = (1, 0, 0, 1)
F = (Fraction(1,3), Fraction(-1,3), 0, Fraction(-1,2))
A, B, C = (0,-1,1,2), (4,-3,3,-2), (5,-2,8,-3)
X, Y, Z = (1,0), (0,1), (2,1)

def det(m):
    a,b,c,d = m
    return a*d-b*c

def inverse(m):
    a,b,c,d = m
    return tuple(Fraction(v,det(m)) if det(m)!=1 else v for v in (d,-b,-c,a))

def mul(m,n):
    a,b,c,d=m
    e,f,g,h=n
    return (a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h)

def act(m,v):
    a,b,c,d=m
    x,y=v
    return (a*x+b*y,c*x+d*y)

def wedge(v,w):
    return v[0]*w[1]-v[1]*w[0]

def sign(n):
    return int(n>0)-int(n<0)

def tr(p):
    return p[0]+p[3]

def matrices():
    # A^i=I+i(A-I).
    def power(i):
        return tuple(x+i*(y-x) for x,y in zip(I,A))
    edges={}
    for name,m,jump in [('A',A,1),('B',B,3),('C',C,2)]:
        for i in range(6-jump):
            p=mul(mul(mul(inverse(F),power(i)),m),mul(power(-i-jump),F))
            assert det(p)==1 and all(int(x)==x for x in p)
            edges[name+str(i)]=(i,i+jump,tuple(map(int,p)))
    return edges

E=matrices()

def neighbors(g,i):
    for e in g:
        a,b,p=E[e]
        if i==a:
            yield e,b,p
        if i==b:
            yield e,a,inverse(p)

def returns(g):
    # Breadth-first spanning tree. Test the complementary loops also in rank >1.
    todo=[0]
    tree=set()
    t={0:I}
    for i in todo:
        for e,j,p in neighbors(g,i):
            if j not in t:
                todo.append(j)
                tree.add(e)
                t[j]=mul(t[i],p)
    if len(t)!=6:
        return None
    return [mul(mul(t[a],p),inverse(t[b])) for e in g if e not in tree
            for a,b,p in [E[e]]]

def circuit(g):
    # Prune the leaves instead of reading the cycle from the spanning tree.
    left=set(g)
    while True:
        counts=Counter(i for e in left for i in E[e][:2])
        dead={e for e in left if any(counts[i]==1 for i in E[e][:2])}
        if not dead:
            break
        left-=dead
    i=min(counts)
    seq=[]
    while left:
        e,j,p=next(neighbors(sorted(left),i))
        seq.append((i,e,j,p))
        left.remove(e)
        i=j
    assert seq[0][0]==i and all(n==2 for n in counts.values())
    return seq

def factor_data(path,reverse_bank=False):
    # A edges are identity W-to-W. Keep the *actual* incoming endpoint
    # after removing A steps, even when successive endpoints differ.
    path=[step for step in path if step[1][0]!='A']
    def bank(e,s):
        if e[0]=='C':
            return 2
        assert e[0]=='B'
        return int((E[e][1]==s)!=reverse_bank)
    p=I
    blocks=[]
    shifts=[]
    for i,(s,e,_,m) in enumerate(path):
        _,f,last,_=path[i-1]
        l,r=bank(f,last),bank(e,s)
        if l!=r:
            a,b=sorted([l,r])
            # Operators pull values back from r to l.
            parts={(0,1):[(X,Z)],(1,2):[(Z,Y)],(0,2):[(X,),(Y,)]}[a,b]
            if l<r:
                parts=parts[::-1]
            for part in parts:
                blocks.append(tuple(act(p,v) for v in part))
            for j in range(a,b):
                shifts.append((j,act(p,(X,Y)[j]),sign(l-r)))
        p=mul(p,m)
    return p,blocks,shifts

def radical_sign(a,b,D):
    # sign(a+b*sqrt(D)), D a nonsquare positive integer
    if a*b>=0:
        return sign(a+b)
    return sign(a)*sign(a*a-b*b*D)

def quadrant(p,v):
    # left eigenvectors (p21,lambda-p11), larger eigenvalue first
    t=tr(p)
    assert t>2 and p[2]
    x,y=v
    a=2*p[2]*x+(t-2*p[0])*y
    return tuple(radical_sign(a,b,t*t-4) for b in (y,-y))

SECTORS=list(product((1,-1),repeat=2))

def possible(p,blocks,sector):
    """Test the ordered height inequalities by integral determinants."""
    sx,sy=sector
    lower,upper=[],[]
    for i,b in enumerate(blocks):
        for v in b:
            x,y=quadrant(p,v)
            x,y=x*sx,y*sy
            if x<0 and y<0:
                return False
            if y<0:
                lower.append((i,v))
            elif x<0:
                upper.append((i,v))
    for i,v in lower:
        for j,w in upper:
            # Last occurrence at or before i.
            u=w if j<=i else act(inverse(p),w)
            if -p[2]*sx*sy*wedge(v,u)<=0:
                return False
    return True

def tests(path,reverse=False):
    p,blocks,shifts=factor_data(path,reverse)
    sectors={s for s in SECTORS if possible(p,blocks,s)}
    # Add signs over a coarser set than an orbit. A nonzero block sum
    # witnesses one orbit with a nonzero constant obstruction.
    sums=Counter()
    for j,v,sgn in shifts:
        sums[quadrant(p,v),j,wedge(v,act(p,v))]+=sgn
    blocked={(-a,-b) for ((a,b),_,_),value in sums.items() if value}
    assert not (sectors & blocked)
    return sectors,blocked

def kind(pair):
    good,bad=pair
    return 'lift' if good else 'obstructed' if len(bad)==4 else 'undecided'

def code(S):
    return ' '.join(''.join('+' if x>0 else '-' for x in s) for s in SECTORS if s in S)

def run():
    ranks=Counter()
    counts=Counter()
    detail=Counter()
    trees=[]
    lifted=set()
    rows=[]
    for n in range(5,13):
        for g in combinations(E,n):
            matrices=returns(g)
            if matrices is None:
                continue
            rank=len(matrices)
            ranks[rank]+=1
            if rank>1:
                assert any(abs(tr(p))>2 and abs(tr(q))>2 and
                           det(tuple(x-y for x,y in zip(mul(p,q),mul(q,p))))
                           for p,q in combinations(matrices,2))
                continue
            if rank==0:
                trees.append(g)
                continue
            path=circuit(g)
            t=tr(matrices[0])
            assert t==tr(factor_data(path)[0]) and abs(t)>2
            degree=1 if t>2 else 2
            pair=tests(path*degree)
            adj=tests(path*degree,True)
            label=kind(pair)
            counts[degree,label]+=1
            detail[degree,len(pair[0]),len(pair[1])]+=1
            if degree==1 and label=='lift':
                lifted.add(frozenset(g))
            if degree==1 and label=='obstructed':
                print('obstruction',*g,'trace',t)
            # Check all choices of starting vertex and both path orientations.
            backwards=[(j,e,i,inverse(m)) for i,e,j,m in reversed(path)]
            for w in (path,backwards):
                for i in range(len(w)):
                    v=w[i:]+w[:i]
                    assert tuple(map(len,tests(v*degree)))==tuple(map(len,pair))
            rows.append((' '.join(g),' '.join(str(i)+e[0]+str(j) for i,e,j,_ in path),
                         t,degree,label,code(pair[0]),code(pair[1]),kind(adj)))
    print('ranks',sorted(ranks.items()))
    print('cover degree, result',sorted(counts.items()))
    print('cover degree, sectors with proof, sectors excluded',sorted(detail.items()))
    ext=Counter(sum(frozenset(g+(e,)) in lifted for e in E if e not in g) for g in trees)
    print('positive lift extensions per tree',sorted(ext.items()))
    assert min(ext)>0 and len(trees)==336
    assert counts=={(1,'lift'):495,(1,'obstructed'):4,(2,'lift'):95,
                    (2,'obstructed'):41,(2,'undecided'):35}
    with Path(__file__).with_name('domains.csv').open('w',newline='') as f:
        writer=csv.writer(f,lineterminator='\n')
        writer.writerow(('edges','cycle','trace','cover','result','lifted','excluded','bank_reversed'))
        writer.writerows(rows)

if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    run()
