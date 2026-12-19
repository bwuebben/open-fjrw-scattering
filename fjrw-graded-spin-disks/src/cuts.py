"""Ordered cuts of balanced spin-disk cylinders, on distinct labels.
The recurrence has no endpoint parameters. Run python3 -B cuts.py.
"""
from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import prod
from pathlib import Path
from random import Random
import sys

X, Y = (1, 0, 1), (0, 1, 1)


def subsets(j):
    k = (j-1) & j
    while k:
        yield k
        k = (k-1) & j


@cache
def partitions(j):
    if not j:
        return ((),)
    low = j & -j
    return tuple((k,) + rest for k in [j, *subsets(j)] if k & low
                 for rest in partitions(j ^ k))


def cuts(r, s, labels, order=-1, tie=1):
    top = (1 << len(labels)) - 1
    profiles = {0: [(r, 0), (0, s)]}
    jumps, diagnostic = {}, {}
    initial = {0: [Q(1), Q(1)]}
    changes = {0: []}

    @cache
    def M(u, v):
        return prod((Q(t+1, p) for z, p in [(u, r), (v, s)]
                     for t in range(z % p, z, p)), start=Q(1))

    def time(j, u):
        return (order*Q(u[1], u[0]), tie*j, u)

    @cache
    def slice_at(j, cut):
        row = initial[j].copy()
        for t, k, x in changes[j]:
            if cut is None or (cut and t < cut):
                row[k] += x
        return tuple((m, c) for m, c in zip(profiles[j], row) if c)

    def moment(j, cut):
        if not j & (j-1):
            return Q((-1)**(labels[j.bit_length()-1][2]))
        value = Q(0)
        for pi in partitions(j):
            if len(pi) < 2:
                continue
            for blocks in product(*(slice_at(b, cut) for b in pi)):
                u, v = (sum(m[i] for m, c in blocks) for i in [0, 1])
                value += M(u, v)*prod(-c for _, c in blocks)
        return value

    for j in range(1, top+1):
        L = [x for i, x in enumerate(labels) if j & (1 << i)]
        a, b = (sum(x[i] for x in L) for i in [0, 1])
        N = 1 + a//r + b//s + sum(d-1 for _, _, d in L)
        P = profiles[j] = [(a % r+r*k, b % s+s*(N-k)) for k in range(N+1)]
        # Earlier high and later low contributions use only proper supports.
        faces = []
        for (B, u), c in jumps.items():
            if B == j or B & j != B:
                continue
            t = time(B, u)
            for (x, y), z in slice_at(j ^ B, t):
                h = (x + u[0]-1, y + u[1]-1)
                faces.append((t, P.index(h), c*z*(x*u[1]-y*u[0])))
        changes[j] = faces.copy()
        for k in range(1, N+1):
            u = (P[k-1][0]+1, P[k][1]+1)
            t = time(j, u)
            D = s*u[0]*M(*P[k-1])
            assert D == r*u[1]*M(*P[k])
            A = moment(j, t)
            H = sum(x*M(*P[i]) for tt, i, x in faces if tt < t and i >= k)
            Lw = sum(x*M(*P[i]) for tt, i, x in faces if tt > t and i < k)
            c = jumps[j, u] = (A-H+Lw)/D
            diagnostic[j, u] = A, H, Lw, D
            changes[j].extend([(t, k-1, -s*u[0]*c), (t, k, r*u[1]*c)])
        # Store the endpoints only after all the events on j are computed.
        initial[j] = [moment(j, ())/M(*P[0])] + [Q(0)]*N if P else []
        assert all(m == P[-1] for m, c in slice_at(j, None))
    return jumps, diagnostic, {j: dict(slice_at(j, None)) for j in range(1, top+1)}


def check():
    sys.path[:0] = [str(Path(__file__).resolve().parents[2] / folder / "src") for folder in ("fjrw-annular-scattering", "fjrw-simultaneous-residues")]
    from check_degrees import open_coefficients, degree
    from reduced import coefficients
    for a, b in [(1, 1), (2, 0), (0, 2), (2, 1), (1, 2), (2, 2), (3, 1), (1, 3)]:
        z = [X]*a + [Y]*b
        j = 2**(a+b)-1
        u = (a+1, b+1)
        for sign in [-1, 1]:
            c, d, _ = cuts(4, 4, z, sign)
            print((a, b), 'r' if sign < 0 else 'g', 'A H L D',
                  *d[j, u], 'original', c[j, u], 'scaled', c[j, u]*2**(a+b))
    for sign in [-1, 1]:
        oracle = open_coefficients(sign < 0)
        for (a, b), v in oracle.items():
            z = [X]*a + [Y]*b
            key = (2**(a+b)-1, (a+1, b+1))
            assert cuts(4, 4, z, sign)[0][key]*2**(a+b) == v
    print('Both coordinates of the independent substitution: 15 supports in both orders')
    rng = Random(87429)
    total = primary = multi = reverse_tests = 0
    cases = [(4, 4, [X]*4), (4, 4, [Y]*4), (4, 4, [X]*4+[Y])]
    for r, s in [(3, 3), (3, 6), (4, 4), (5, 3), (4, 5)]:
        for n in range(1, 5):
            for _ in range(30):
                z = [(rng.randrange(r-1), rng.randrange(s-1), rng.randrange(4))
                     for _ in range(n)]
                cases.append((r, s, z))
    for r, s, z in cases:
        h = (1 << len(z))-1
        R, _, final = cuts(r, s, z)
        G, _, final2 = cuts(r, s, z, 1)
        assert final == final2 and R == cuts(r, s, z, -1, -1)[0]
        end = coefficients(r, s, z, maximum=True)
        assert final[h] == ({end.profile: end.labelled} if end.labelled else {})
        primary += any(i[2] == 0 for i in z)
        multi += sum(B == h for B, u in R) > 1
        total += 1
        choices = defaultdict(list)
        for (B, u), c in R.items():
            if c:
                choices[B].append((u, c))
        reverse = defaultdict(Q)
        for pi in partitions(h):
            for selected in product(*(choices[B] for B in pi)):
                U = [u for u, c in selected]
                k = tuple(1+sum(u[i]-1 for u in U) for i in (0, 1))
                reverse[k] += (-1)**(len(pi)-1)*degree(U)*prod(c for u, c in selected)
        assert {u: c for u, c in reverse.items() if c} == {
            u: c for (B, u), c in G.items() if B == h and c}
        reverse_tests += 1
        if total <= 3:
            print('First carry family', len(z), 'r', {u: str(c) for (B,u),c in R.items() if B==h},
                  'g', {u: str(c) for (B,u),c in G.items() if B==h})
    print('Endpoint and tie checks', total, 'with primaries', primary, 'multiple edges', multi)
    print('Reversal by independent common evaluation degrees', reverse_tests)


if __name__ == '__main__':
    check()
