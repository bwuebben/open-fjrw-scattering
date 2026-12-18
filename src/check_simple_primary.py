"""Primary potentials below central charge one, Paper I.

Two independent recursions: symmetric exponential coefficients, and
partitions of distinct labels grouped by the block of the first label.
"""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import comb, factorial, prod
from pathlib import Path


def gamma_factor(x, r):
    return prod(Q(h+1,r) for h in range(x % r, x, r))


def compute(r,s):
    types = list(product(range(r-1),range(s-1)))
    weights = [r*s-s*a-r*b for a,b in types]
    zero = (0,)*len(types)

    def vectors(i=0, rest=r*s):
        if i == len(types):
            yield ()
            return
        for k in range(rest//weights[i]+1):
            for v in vectors(i+1,rest-k*weights[i]):
                yield (k,)+v

    def totals(v):
        return tuple(sum(k*t for k,t in zip(v,col)) for col in zip(*types))

    def profile(v):
        x,y = totals(v)
        if x//r+y//s == sum(v)-1:
            return x%r,y%s

    admissible = sorted([v for v in vectors() if profile(v)],key=sum)
    exp = {(zero,0,0): Q(1)}
    rows = {}
    for v in admissible:
        a,b = profile(v)
        c = Q(1) if sum(v)==1 else -sum(f*gamma_factor(i,r)*gamma_factor(j,s)
                                        for (u,i,j),f in exp.items() if u == v)
        rows[v] = (-1)**(sum(v)-1)*c
        if not c:
            continue
        new = defaultdict(Q,exp)
        for (u,i,j),f in exp.items():
            for l in range(1,r*s+1):
                u = tuple(h+k for h,k in zip(u,v))
                i,j = i+a,j+b
                if sum(h*k for h,k in zip(u,weights))>r*s:
                    break
                new[u,i,j] += f*c**l/factorial(l)
        exp = new

    @lru_cache(None)
    def partition(v):
        if v == zero:
            return {(0,0):Q(1)}
        first = next(i for i,t in enumerate(v) if t)
        out = defaultdict(Q)
        for u in admissible:
            if not u[first] or any(i>j for i,j in zip(u,v)):
                continue
            a,b = profile(u)
            m = prod(comb(j-(l==first),i-(l==first)) for l,(i,j) in enumerate(zip(u,v)))
            rem = tuple(j-i for i,j in zip(u,v))
            for (x,y),c in partition(rem).items():
                out[x+a,y+b] += m*labelled[u]*c
        return out

    labelled = {}
    for v in admissible:
        labelled[v] = Q(0)
        # Calling on the whole set first omits its initially zero single block.
        blocks = partition(v)
        c = Q(1) if sum(v)==1 else -sum(t*gamma_factor(x,r)*gamma_factor(y,s)
                                       for (x,y),t in blocks.items())
        labelled[v] = c
        blocks[profile(v)] += c
        assert c == (-1)**(sum(v)-1)*rows[v]*prod(map(factorial,v))
        if r == 2:
            b = profile(v)[1]
            assert rows[v] == Q(prod(b+i for i in range(1,sum(v))),
                                s**(sum(v)-1)*prod(map(factorial,v)))
    return rows


def word(v):
    return ''.join(chr(65+i)+('^'+str(a) if 1<a<10 else '^{'+str(a)+'}' if a>=10 else '')
                   for i,a in enumerate(v) if a)


if __name__ == '__main__':
    for s in range(2,19):
        compute(2,s)
    print("Type A formula checked through s=18.")
    for s,count in [(3,5),(4,13),(5,57)]:
        rows = compute(3,s)
        terms = [(word(v),c) for v,c in rows.items() if c and sum(v)>1]
        assert sum(bool(c) for c in rows.values()) == count
        print("s =", s, "nonzero including linear =",count,
              "zeros =",[word(v) for v,c in rows.items() if not c])
        print(terms)
        if s == 5:
            # Parse both the powers and the fractions in the printed table.
            source = (Path(__file__).resolve().parents[1]/'central-charge-threshold/main.tex').read_text()
            body = source.split('% E8 entries begin')[1].split('% E8 entries end')[0]
            data = [z.strip() for line in body.strip().splitlines()
                    for z in line.strip().rstrip('\\').split('&') if z.strip()]
            assert len(data) == 2*len(terms)
            assert dict(zip(data[::2],map(Q,data[1::2]))) == dict(terms)
            print("All 49 nonlinear E8 terms match the printed table.")
