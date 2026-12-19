"""Exact checks independent of the open endpoint values. Python 3.11+."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import prod
from pathlib import Path
import sys

from cuts import cuts, X, Y

sys.path[:0] = [str(Path(__file__).resolve().parents[2] / folder / "src") for folder in ("fjrw-annular-scattering", "fjrw-simultaneous-residues")]


def flags():
    # Compare the staircase HHV with HVV based at a small positive offset.
    def edges(word):
        x = y = 0
        for i, a in enumerate(word):
            yield a, x, y, word[i+1:] + word[:i]
            x += a == "H"
            y += a == "V"

    cyclic, lifts = Counter(), Counter()
    for (a, x, y, left), (b, u, v, right) in product(edges("HHV"), edges("HVV")):
        if a == b:
            continue
        # Lattice translate of the second path up to the two end vectors.
        dx, dy = (x-u, y-v-1) if a == "H" else (x-u-1, y-v)
        lift = (dx+dy) % 3
        word = left+right
        cyclic_order = min(word[i:]+word[:i] for i in range(4))
        delta = 1 if a == "H" else -1
        # Cylinder signs on the factors are + and -, comparison sign -delta.
        weight = -delta * Q(1, 2) * Q(-1, 2)
        cyclic[cyclic_order] += weight
        lifts[lift] += weight
        print(a+b, left, right, cyclic_order, lift, weight)
    assert cyclic == {"HHVV": Q(1, 4), "HVHV": Q(1, 2)}
    assert lifts == {j: Q(1, 4) for j in range(3)}
    assert -1 + sum(cyclic.values()) == Q(-1, 4)
    print("Cyclic and lift weights", *cyclic.values(), "/", *lifts.values())


def endpoints():
    # An affine polynomial is represented by (constant, coefficient of m).
    # Y acts on the X minimum, X acts on the Y maximum.
    def action(m, u, c):
        return c*(m[0]*u[1]-m[1]*u[0])

    def add(f, c):
        return (f[0]+c, f[1])

    low = add((0, 1), action((1, 4), (1, 2), Q(-1, 2)) * -4)
    high = (0, 0)
    # The maximum of Y has exponent (4,1) and coefficient -4.
    high = add(high, action((4, 1), (2, 1), Q(-1, 2)) * -4)
    assert low == (-4, 1) and high == (4, 0)
    transfer = tuple(Q(t, 8) for t in low)
    assert transfer == (Q(-1, 2), Q(1, 8))
    assert (low[0]+high[0], low[1]+high[1]) == (0, 1)
    m = (Q(4)*2-low[0])/low[1]  # open moment, before X and the mixed event
    c = transfer[0] + transfer[1]*m
    assert m == 12 and c == 1
    assert [action(p, (2, 2), c) for p in [(1, 0), (0, 1)]] == [2, -2]
    print("Incoming m", m, "singleton-only", low[0]+m, high[0], "mixed", c)


def examples():
    from check_degrees import degree, partitions
    for a, b, expected in [(1, 1, [4,-3]), (2, 1, [-24,26,-6]), (1, 2, [-24,26,-6]),
                           (2, 2, [256,-416,208,-24]), (3, 1, [192,-252,96,-6]),
                           (1, 3, [192,-252,96,-6])]:
        z = [X]*a + [Y]*b
        n = len(z)
        R = cuts(4, 4, z)[0]
        G = cuts(4, 4, z, 1)[0]
        row = [0]*n
        for pi in partitions(tuple(range(n))):
            chosen = [(sum(1 << i for i in B),
                       (1+sum(i < a for i in B), 1+sum(i >= a for i in B))) for B in pi]
            N = degree([u for _, u in chosen])
            row[len(pi)-1] += (-1)**(len(pi)-1)*N*prod(R[k] for k in chosen)*2**n
        assert row == expected and sum(row) == 2**n*G[2**n-1, (a+1,b+1)]
        print("Blocks", (a, b), *row, "=", sum(row))

    N = 0
    for r, s in [(3, 3), (3, 6), (4, 4), (5, 7)]:
        for a, b, c, d in product(range(r-1), range(s-1), range(r-1), range(s-1)):
            if a+c >= r or b+d >= s:
                continue
            w = a+c+1, b+d+1
            if Q(b+1,a+1) < Q(w[1],w[0]) < Q(d+1,c+1):
                z = [(a,b,1),(c,d,1)]
                assert cuts(r,s,z,-1)[0][3,w] == Q(1,(b+1)*(c+1))
                assert cuts(r,s,z,1)[0][3,w] == Q(1,(a+1)*(d+1))
                N += 1
    print("Strict intermediate slopes", N, "pairs, both orders")


def collapse():
    # After discrete Fourier projection the exponent cannot be zero.
    count = 0
    for e, a, b in product(range(2, 66, 2), range(1, 8), range(8)):
        for l in range(e//2+1):
            power = (a+1)*Q(l,e) + (b+1)*(1-Q(2*l,e))
            assert power >= min(Q(a+1,2), b+1) >= 1
            count += 1
    print("Positive exponents for the projection estimates", count)


if __name__ == "__main__":
    flags()
    endpoints()
    examples()
    collapse()
