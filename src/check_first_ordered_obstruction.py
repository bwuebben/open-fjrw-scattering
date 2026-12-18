"""Paper II. Compute the first obstruction from both endpoints, in exact arithmetic.

Use labelled exponential generating functions. Each large exponent parameter
is symbolic in a range where ceil(2*i/parameter)=1. The only lower fields
which can combine there have the same degree, hence order is immaterial.
"""
from collections import Counter, defaultdict
from math import factorial, prod, comb

from sympy import Integer, Rational, Symbol, cancel, factor, symbols


def partitions(i, start=1):
    if i == 0:
        yield ()
    for j in range(start, i + 1):
        for tail in partitions(i - j, j):
            yield (j,) + tail


def factors(r, s, n):
    def ceiling(i, d):
        return 1 if isinstance(d, Symbol) else (2*i + d - 1) // d

    def residue(i, d):
        return ceiling(i, d)*d - 2*i

    counts = {i: i + 1 - ceiling(i, r) - ceiling(i, s) for i in range(1, n + 1)}
    assert counts[n] == 2 and max(counts[i] for i in range(1, n)) == 1

    def profile(i, p):
        return residue(i, r) + p*r, residue(i, s) + (counts[i] - p)*s

    def moment(i, exponent, d):
        a = residue(i, d)
        steps = cancel((exponent - a)/Integer(d)) if isinstance(d, int) else cancel((exponent - a)/d)
        assert steps.is_Integer and steps >= 0
        return prod((a + 1 + j*d) / (Integer(1)*d) for j in range(int(steps)))

    def weight(i, x, y):
        return moment(i, x, r) * moment(i, y, s)

    def endpoint(greatest):
        result = {(0, r, 0): Integer(1), (0, 0, s): Integer(1)}
        invariants = {}
        degrees = {}
        for i in range(1, n + 1):
            if counts[i] < 0:
                continue
            x, y = degrees[i] = profile(i, counts[i] if greatest else 0)
            value = Integer(i == 1)
            for blocks in partitions(i):
                if any(j not in invariants for j in blocks):
                    continue
                u, v = map(sum, zip(*(degrees[j] for j in blocks)))
                multiplicity = factorial(i) // (
                    prod(factorial(j) for j in blocks)
                    * prod(factorial(m) for m in Counter(blocks).values()))
                value -= multiplicity * weight(i, u, v) * prod(invariants[j] for j in blocks)
            invariants[i] = factor(value / weight(i, x, y))
            result[i, x, y] = (-1)**(i-1)*invariants[i]/factorial(i)
        return result

    def apply(w, term):
        j, u, v, c = term
        result = defaultdict(lambda: Integer(0), w)
        for (i, x, y), a in w.items():
            for k in range(1, (n-i)//j + 1):
                a = factor(a*c*((v+1)*x - (u+1)*y)/k)
                if not a:
                    break
                i, x, y = i+j, x+u, y+v
                result[i, x, y] += a
        return result

    def ordered(terms):
        if isinstance(s, Symbol):
            assert 2*terms[0][0] >= n if terms else True
            return terms
        return sorted(terms, key=lambda t: Rational(t[2]+1, t[1]+1))

    low, high = endpoint(False), endpoint(True)
    terms = []
    for i in range(2, n+1):
        if counts[i] < 1:
            continue
        w = low
        for term in ordered(terms):
            w = apply(w, term)
        for p in range(counts[i]):
            x, y = profile(i, p)
            c = factor((w.get((i,x,y), Integer(0)) - high.get((i,x,y), 0))/((x+1)*s))
            if c:
                terms.append((i, x, y-s, c))
                w = apply(w, terms[-1])
        assert all(cancel(w.get((i,*profile(i,p)),0) - high.get((i,*profile(i,p)),0)) == 0
                   for p in range(counts[i]+1))
    # Invert the complete product and check all coefficients, including the middle row.
    w = high
    for i, x, y, c in reversed(ordered(terms)):
        w = apply(w, (i,x,y,-c))
    assert all(cancel(w.get(key,0)-low.get(key,0)) == 0 for key in w.keys() | low.keys())
    return [(i, x, y, factor(c*factorial(i))) for i,x,y,c in terms]


def main():
    rows = {(3,7,21):(4,66), (3,8,12):(97,57), (3,9,9):(68,86),
            (3,10,9):(9,27), (3,11,9):(62,11), (4,5,10):(18,68),
            (4,6,6):(25,9), (4,7,6):(32,69), (5,5,5):(28,28),
            (5,6,5):(55,37), (5,7,5):(15,53)}
    for (r,s,n), residues in rows.items():
        terms = factors(r,s,n)
        top = [c for i,x,y,c in terms if i == n]
        assert tuple(int(c.p)*pow(int(c.q),-1,101)%101 for c in top) == residues
        print((r,s,n), top, residues)
        if (r,s) == (3,10):
            coeff = {(i,x,y):c for i,x,y,c in terms}
            assert (coeff[4,1,2], coeff[5,2,0]) == (Rational(1,150), Rational(1,1250))
            assert 90 < comb(9,4)
            assert coeff[9,3,2] + 90*7*coeff[4,1,2]*coeff[5,2,0] == 0

    r, s = symbols('r s')
    for d,n,L,H in [(3,6,-2*(s-2)*(s**2-10*s+27)/(9*s**4),prod(s-j for j in range(7,11))/(3*s**5)),
                    (4,4,-1/(8*s**2),(s-6)*(s-5)/(4*s**3)),
                    (5,4,2*(s-5)/(25*s**2),(s-6)*(s-5)/(5*s**3)),
                    (r,3,(r-4)/(r**2*s),(s-4)/(r*s**2))]:
        terms = factors(d,s,n)
        expected = ([1/(d*s)] if d!=3 else [(s-4)/(3*s**2), (s-6)*(s-5)/(3*s**3),
                                            (s-8)*(s-7)*(s-6)/(3*s**4)])
        if n == 4:
            expected.append((s-4)/(d*s**2))
        assert len(terms) == len(expected)+2
        assert all(cancel(t[3]-value)==0 for t,value in zip(terms, expected+[L,H]))
        print((d,s,n), terms)
    print("All 11 finite pairs, 4 symbolic ranges and the unordered cancellation verified.")


if __name__ == '__main__':
    main()
