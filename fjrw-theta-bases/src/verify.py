"""Second check. No imports from the program that produced the CSV.

Find strict integral heights by an approximate search, then check them
using only exact signs. Compute first variations in east sheet frames
before the cancellation of repeated west crossings.
"""
from collections import Counter
import csv
from decimal import Decimal as D, getcontext
from itertools import combinations
from pathlib import Path

getcontext().prec=100
I=((1,0),(0,1))
def dot(a,b):return a[0]*b[0]+a[1]*b[1]
def wedge(a,b):return a[0]*b[1]-a[1]*b[0]
def inv(m):
    (a,b),(c,d)=m
    assert a*d-b*c==1
    return ((d,-b),(-c,a))
def mv(m,v):return tuple(dot(r,v) for r in m)
def vm(v,m):return tuple(dot(r,v) for r in zip(*m))
def mm(m,n):return tuple(vm(r,n) for r in m)
def trace(m):return m[0][0]+m[1][1]

# The edges table is from the earlier, separate sympy enumeration.
table={'A':[I]*5,
       'B':[((13,-27),(-12,25)),((-75,163),(-52,113)),((-203,453),(-108,241))],
       'C':[((-1,2),(-20,39)),((-113,237),(-72,151)),
            ((-285,622),(-148,323)),((-517,1157),(-248,555))]}
jump={'A':1,'B':3,'C':2}
edges={t+str(i):{i,i+jump[t]} for t in table for i in range(len(table[t]))}

def validate_circuits(rows):
    live=set()
    for s in combinations(edges,6):
        # Connected iff no cut containing vertex 0 has no crossing edge.
        for mask in range(1,63,2):
            cut={i for i in range(6) if mask>>i & 1}
            if all(len(cut & edges[e])!=1 for e in s):
                break
        else:
            live.add(frozenset(s))
    assert len(rows)==len(live)==670
    for row in rows:
        g=frozenset(row['edges'].split())
        live.remove(g)
        w=row['cycle'].split()
        assert len({x[0] for x in w})==len(w)
        for i,(a,t,b) in enumerate(w):
            assert w[i-1][2]==a
            assert abs(int(a)-int(b))==jump[t]
            assert t+min(a,b) in g

def read(w):
    """Compute pulled-back shifts from local identities E=(exp A exp B) W."""
    prefix=I
    const=[]
    ends=[]
    for a,t,b in w:
        m=table[t][int(min(a,b))]
        if a>b:m=inv(m)
        after=mm(prefix,m)
        if t=='B':
            # E to R differs by the second singleton at degree one.
            for label in [0,1]:
                if a<b or label==1:const.append((prefix,label,1))
                if a>b or label==1:const.append((after,label,-1))
        if t!='A':
            left,right=('E','E') if t=='C' else ('W','R') if a<b else ('R','W')
            ends.extend([(left,prefix),(right,after)])
        prefix=after
    intervals=[]
    for i in range(0,len(ends),2):
        source,q=ends[i]
        prev=ends[i-1][0]
        if source==prev:continue
        x,y=zip(*q)
        z=(2*x[0]+y[0],2*x[1]+y[1])
        if source=='W' and prev=='E':intervals.extend([[x],[y]])
        elif source=='E' and prev=='W':intervals.extend([[y],[x]])
        elif 'E' in [source,prev]:intervals.append([y,z])
        else:intervals.append([z,x])
    return prefix,intervals,const

def eigensign(a,b,t):
    # sign(a + lambda*b) for larger root of T^2-t*T+1
    c=2*a+t*b
    if b*c<0:
        return (1 if c>0 else -1)*(1 if c*c>b*b*(t*t-4) else -1)
    assert b+c
    return 1 if b+c>0 else -1

def quad(p,v):
    a=p[1][0]*v[0]-p[0][0]*v[1]
    t=trace(p)
    return (eigensign(a,v[1],t),eigensign(a+t*v[1],-v[1],t))

def get_heights(p,blocks,sx,sy):
    if not blocks:return []
    t=trace(p)
    l=(D(t)+(D(t*t-4)).sqrt())/2
    X=(D(sx*p[1][0]),sx*(l-p[0][0]))
    Y=(D(sy*p[1][0]),sy*(1/l-p[0][0]))
    # Solve recursively by propagating strict lower requirements backward.
    # A small separation also handles equal consecutive bounds.
    lo=[]
    for vs in blocks:
        r=D('1e-25')
        for v in vs:
            if dot(X,v)>0:r=max(r,-dot(Y,v)/dot(X,v))
        lo.append(r)
    factor=1+D('1e-25')
    last=D(0)
    for _ in range(3):
        result=[]
        for b in reversed(lo):
            last=max(last,b)*factor
            result.append(tuple(int((x*last+y)*D('1e82')) for x,y in zip(X,Y)))
        last/=l*l
    return result[::-1]

def check_heights(p,blocks,sgn):
    sx,sy=sgn
    rows=get_heights(p,blocks,sx,sy)
    if not rows:return
    # Test both eigenbasis components strictly positive, then strictly
    # decreasing projective position and positivity on every wall block.
    c=p[1][0]
    t=trace(p)
    orientation=-sx*sy*(1 if c>0 else -1)
    nxt=rows[1:]+[vm(rows[0],inv(p))]
    for row,right,vs in zip(rows,nxt,blocks):
        a,b=row
        assert eigensign(a*(t-p[0][0])-b*c,-a,t)*sy==orientation
        assert eigensign(c*b+p[0][0]*a,-a,t)*sx==orientation
        assert wedge(row,right)*orientation>0
        assert min(dot(row,v) for v in vs)>0

def obstructions(p,terms):
    # Constant coefficient of a singleton on -e_j is +/- 1/2.
    sums=Counter()
    for q,j,s in terms:
        v=mv(q,I[j])
        sector=quad(p,(-v[0],-v[1]))
        sums[sector,j,wedge(v,mv(p,v))]+=s*(1-2*j)
    return {k[0] for k,h in sums.items() if h}

def parse(s):return {tuple(1 if x=='+' else -1 for x in v) for v in s.split()}

def run():
    with Path(__file__).with_name('domains.csv').open() as f:
        rows=list(csv.DictReader(f))
    validate_circuits(rows)
    certificates=excluded=0
    for r in rows:
        w=r['cycle'].split()
        assert trace(read(w)[0])==int(r['trace'])
        p,blocks,terms=read(w*int(r['cover']))
        assert trace(p)>2
        for sector in parse(r['lifted']):
            check_heights(p,blocks,sector)
            certificates+=1
        blocked=obstructions(p,terms)
        assert blocked==parse(r['excluded'])
        excluded+=len(blocked)
    print('670 circuits verified by cut tests')
    print(certificates,'sector certificates verified with exact integral heights or empty words')
    print(excluded,'sector obstructions reproduced from east chamber first variations')
if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    run()
