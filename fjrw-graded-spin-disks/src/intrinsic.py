"""Finite consistency checks. Run with sage -python -B intrinsic.py."""
from collections import Counter
from itertools import combinations, product
from math import factorial, gcd, prod
from pathlib import Path
import sys

from sage.all import (GF, QQ, QuadraticField, PolynomialRing, matrix, binomial,
                      block_diagonal_matrix, identity_matrix)

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "fjrw-simultaneous-residues/src"))
from check_residue_fibers import fused, length


def interpolation():
    # Work directly in independent coordinates for the two evaluation spaces.
    K = QuadraticField(-1, "I")
    z = PolynomialRing(K, "z").gen()
    I = K.gen()
    tested = 0
    for n in range(1, 5):
        p = [K(i * i + (1+i) * I) for i in range(n)]
        for mult in product(range(1, 4), repeat=n):
            h = sum(mult)
            # On the kth divided derivative, multiplication has a lower Jordan block.
            ev = matrix(K, [[binomial(j, k)*x**(j-k) if j >= k else 0
                             for j in range(h)]
                            for x, m in zip(p, mult) for k in range(m)])
            tail = matrix(K, [[K(-l-1)**j for j in range(h)] for l in range(h)])
            blocks = [matrix(K, m, m, lambda i, j: x*(i == j) + (i == j+1))
                      for x, m in zip(p, mult)]
            T = block_diagonal_matrix(blocks)
            change = tail * ev.inverse()
            A = change * T * change.inverse()
            pol = prod((z-x)**m for x, m in zip(p, mult))
            assert A.charpoly()(z) == pol
            assert (K(7)*identity_matrix(K, h)-A).determinant() == pol(7)
            # The kernel in degree h is recovered by solving the jet conditions.
            top = matrix(K, [[binomial(h, k)*x**(h-k)]
                             for x, m in zip(p, mult) for k in range(m)])
            c = -ev.solve_right(top)
            assert pol == z**h + sum(c[j, 0]*z**j for j in range(h))
            tested += 1
    print("Witten evaluation / jet interpolation over Q(i):", tested)


def duality():
    z = PolynomialRing(QQ, "z").gen()
    steps = 0
    for a, b in product(range(1, 7), repeat=2):
        first = [QQ(i+1) for i in range(a)]
        second = [QQ(-2*i-1) for i in range(b)]
        for S, D in [(first, second), (second, first)]:
            P, Q = (prod(z-x for x in C) for C in (S, D))
            basis = [P.quo_rem(z-x)[0] / P.derivative()(x) for x in S]
            for x, e in zip(S, basis):
                # Local trace of Q^2 on the idempotent e in Q[z]/P.
                assert ((e * Q**2) % P)[len(S)-1] == Q(x)**2/P.derivative()(x)
                steps += 1
    print("Local trace and simple residue evaluations:", steps)


def sign_and_clusters():
    tests = 0
    for k in product(range(4), repeat=2):
        u, v = k[0]+1, k[1]+1
        # Count actual ordered choices. Use a disjoint copy as the second disk.
        for A, B in product(range(6), repeat=2):
            h = k[0]+A+1
            l = k[1]+B+1
            cut = sum((1 if a == 2 else -1)
                      for a in [1]*h + [2]*l for b in [1]*u + [2]*v if a != b)
            assert cut == -v*A+u*B == u*l-v*h
            tests += 1
    print("Rootless signs vs. cluster orders:", tests)


def spin_corrections():
    cases = ramond = 0
    for s in range(3, 14):
        for bi, bj in product(range(s-1), repeat=2):
            for di, dj in product(range(1, 5), repeat=2):
                q, c = divmod(bi + bj, s)
                anchor = s-2-c
                assert (anchor+bi+bj+2) % s == 0
                assert (anchor == -1) == (c == s-1)
                B = bi + bj + s*(di+dj-2)
                assert c + s*(di+dj-2+q) == B
                bd = (s-2)*(s+B+1)
                assert 2+2*c+bd+2*s*(di+dj-2+q) == s*(s+B-1)
                ramond += int(c == s-1)
                cases += 1
    print("Coarse node twists and degrees:", cases, "including Ramond", ramond)


def braid_orbits():
    # Signed braid action at an ordered real row of points shifted into H.
    # A positive half twist swaps two slots and reverses one sign.
    for a in range(1, 11):
        def orbit(exchange):
            seen = {0}
            stack = [0]
            while stack:
                x = stack.pop()
                neighbors = [x ^ ((1 << a) - 1)]  # frame
                for i in range(a - 1):
                    neighbors.append(x ^ (3 << i))  # full twist
                    if exchange:
                        y = x ^ (3 << i) if ((x >> i) & 3) in (1, 2) else x
                        neighbors.append(y ^ (1 << i))
                for y in neighbors:
                    if y not in seen:
                        seen.add(y)
                        stack.append(y)
            return len(seen)
        assert orbit(True) == 2**a
        assert orbit(False) == 2**(a - int(a % 2 == 0))
    # Two-mark exceptional rule, sample local inputs g=3, v1=1, v2=2.
    def outputs(g, v, orientation):
        for i, j in product((1, -1), repeat=2):
            k, l = (1, 2) if orientation*i*j == 1 else (2, 1)
            yield (g[0]+i*k*v[0], g[1]+j*l*v[1])
    first = Counter(outputs((3, 3), (1, 2), 1))
    second = Counter(outputs((3, 3), (2, 1), -1))
    assert first == Counter((y, x) for x, y in second.elements())
    assert sorted(x for x, _ in first.elements()) == [1, 2, 4, 5]
    assert sorted(y for _, y in first.elements()) == [-1, 1, 5, 7]
    print("Labelled and symmetric sign orbits, sizes 1-10; two-mark exception: OK")


def cycles():
    # Act directly on root choices over t^(m+2)=eta, then on the s scales.
    tests = 0
    for s in range(3, 10):
        for B in range(10):
            m = s+B
            for pair in range(B+1):
                d = pair + 2
                todo = set(product(range(m+2), range(s)))
                cycle = []
                while todo:
                    j, k = next(iter(todo))
                    l = 0
                    while (j, k) in todo:
                        todo.remove((j, k))
                        j += 1
                        if j == m+2:
                            j, k = 0, (k-d) % s
                        l += 1
                    cycle.append(l)
                assert cycle == [(m+2)*s//gcd(d, s)]*gcd(d, s)
                for n in range(3, 9):
                    blocks = m * prod(range(m+3, m+n))
                    simple = s*factorial(m+n-1)//factorial(m)
                    clean = s*factorial(m+n-1)//factorial(m+1)
                    assert clean + blocks*sum(cycle) == simple
                    if (m, s, n) == (4, 4, 4):
                        print("Quartic affine monodromy:", {1: clean, cycle[0]: blocks*len(cycle)})
                    tests += 1
    print("Scale and monodromy consistency tests:", tests)


def affine_sample(p):
    # A point of the arc R1+R2=13, R3=29, R4=43. Set w4=1.
    k = GF(p)
    R = PolynomialRing(k, "w", 3, order="degrevlex")
    w = list(R.gens()) + [R.one()]
    targets = (51, -38, 29, 43)
    assert all(k(sum(c)) for j in range(1, 5) for c in combinations(targets, j))
    disc = prod(w)*prod(x-y for x, y in combinations(w, 2))
    equations = [sum(a*x**j for a, x in zip(targets, w)) for j in range(5, 8)]
    projected = length(R, disc, equations)
    assert projected == 210
    # Reduced ideal of the affine double-pole system, including the derivative.
    double = fused(4, (0, 0, 0, 0), p)
    assert double == 168
    # Limit of the rescaled projective system, v=zeta*u, w4=1.
    zeta, u, v = R.gens()
    leading = [sum(zeta**j for j in range(5)),
               (1-zeta)*u**6 + 29*v**6 + 43, 29*v**7 + 43]
    escape = length(R, (1-zeta)*u*v*(1-v), leading)
    assert escape == 168
    assert 4*projected == double + 4*escape
    print("Prime", p, "projective simple, affine double, projective escape:",
          projected, double, escape)


if __name__ == "__main__":
    interpolation()
    duality()
    sign_and_clusters()
    spin_corrections()
    braid_orbits()
    cycles()
    for prime in (1009, 10007):
        affine_sample(prime)
