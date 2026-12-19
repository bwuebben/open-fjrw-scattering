"""Exact signed assignment through iterated crossings, including the backward shear."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import floor
from typing import NamedTuple
from check import counts, det, prefix


class State(NamedTuple):
    word: str
    base: tuple
    end: tuple
    params: tuple
    sign: int


def point(i):
    return (Q(i + 1, 19), Q((3 * i + 4) % 17, 17))


def leaf(i, word):
    return State(word, point(i), point(i), (), 1)


def joins(A, B):
    # Keep full rational lifts. The chosen base coordinates are in [0,1).
    u, v = counts(A.word), counts(B.word)
    ax, ay = A.base
    bx, by = B.base
    assert ax != bx and ay != by and det(u, v) > 0
    for i, (x, y, a) in enumerate(prefix(A.word)):
        for j, (z, w, b) in enumerate(prefix(B.word)):
            if a == b:
                continue
            if a == "H":
                left, right = (ax + x + (bx-ax) % 1, ay + y), (bx + z, by + w + (ay-by) % 1)
            else:
                left, right = (ax + x, ay + y + (by-ay) % 1), (bx + z + (ax-bx) % 1, by + w)
            nu = tuple(i - j for i, j in zip(left, right))
            assert all(x.denominator == 1 for x in nu)
            word = A.word[i+1:] + A.word[:i] + B.word[j+1:] + B.word[:j]
            sign = A.sign * B.sign * (1 if a == "H" else -1)
            yield word, sign, left, nu, u, v


def solve(a, b, nu, u, v):
    rhs = tuple(i - j + k for i, j, k in zip(nu, a, b))
    s, t = det(rhs, v) / det(u, v), det(rhs, u) / det(u, v)
    assert all(x + s * h == y + t * k + d for x, h, y, k, d in zip(a, u, b, v, nu))
    return s, t


def combine(A, B):
    for word, sign, hits, nu, u, v in joins(A, B):
        s, t = solve(A.end, B.end, nu, u, v)
        base = tuple(x % 1 for x in hits)
        end = tuple(x + s * h - floor(y) for x, h, y in zip(A.end, u, hits))
        yield State(word, base, end, A.params + B.params + (s % 1, t % 1), sign)


def check(states, expected):
    degree = Counter()
    for state in states:
        degree[state.params] += state.sign
    assert len(degree) == expected and set(degree.values()) == {1}
    return len(states), len(degree)


def fold(W, start=0):
    if len(W) == 1:
        yield [leaf(start, W[0])], 1
        return
    for i in range(1, len(W)):
        for left, dl in fold(W[:i], start):
            for right, dr in fold(W[i:], start+i):
                d = det(counts(left[0].word), counts(right[0].word))
                if d > 0:
                    yield [c for a, b in product(left, right) for c in combine(a, b)], d * dl * dr


def rooted(A, blocks, history=()):
    if blocks:
        for B in blocks[0]:
            for word, sign, hits, nu, u, v in joins(A, B):
                new = State(word, tuple(x % 1 for x in hits), (), A.params + B.params, sign)
                yield from rooted(new, blocks[1:], history + ((B.end, nu, u, v),))
        return
    b = (Q(0), Q(0))
    params = A.params
    for a, nu, r, u in reversed(history):
        t, q = solve(b, a, nu, r, u)
        sigma, s = t, q + t
        b = tuple((x + sigma * (i + j)) % 1 for x, i, j in zip(b, r, u))
        assert b == tuple((y + s * j) % 1 for y, j in zip(a, u))
        params += (sigma % 1, s % 1)
    yield A._replace(params=params)


if __name__ == "__main__":
    trees = choices = solutions = 0
    for n in range(2, 6):
        for words in product(("HHV", "HVV"), repeat=n):
            for states, d in fold(words):
                c, e = check(states, d)
                trees += 1
                choices += c
                solutions += e
    print("Ordinary ordered trees, histories, phase solutions:", trees, choices, solutions)
    pair, d = next(fold(("HHV", "HVV")))
    assert check(list(rooted(leaf(9, "HHHH"), [pair])), 24) == (40, 24)
    print("Quartic balanced input: 40 histories over 24 lifts, signed degree +1 per lift")
    seed = leaf(9, "HHHHHHHHHV")
    for sequence in ([pair], [pair, [leaf(2, "VHV")]],
                     [[leaf(2, "HVH")], pair, [leaf(3, "VVH")]]):
        r, expected = counts(seed.word), 1
        for group in sequence:
            u = counts(group[0].word)
            expected *= det(r, u) * sum(row.sign for row in group)
            r = tuple(x + y - 1 for x, y in zip(r, u))
        print("Spine attachments, histories, phase solutions:", len(sequence),
              *check(list(rooted(seed, sequence)), expected))
