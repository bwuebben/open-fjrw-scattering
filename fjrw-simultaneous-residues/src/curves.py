"""Labelled swaps, incidence determinants and independent wall checks."""

from fractions import Fraction as Q
from math import factorial as fac
from functools import lru_cache


def det(u, v):
    return u[0] * v[1] - u[1] * v[0]


X, Y = (2, 1), (1, 2)


def merge(u, v):
    return (u[0] + v[0] - 1, u[1] + v[1] - 1)


@lru_cache(None)
def sort(a, b, right=False):
    # A record stores contact, label set, multiplicity and tree shape.
    word = [(v, 1 << i, 1, v) for i, v in enumerate([X] * a + [Y] * b)]
    if right:
        word.reverse()
    k = 0
    while k + 1 < len(word):
        i, j = word[k : k + 2]
        if right:
            i, j = j, i
        u, h, c, t = i
        v, l, d, s = j
        D = det(u, v)
        if D <= 0:
            k += 1
            continue
        mid = [] if h & l else [(merge(u, v), h | l, D * c * d, (t, s))]
        word[k : k + 2] = [i] + mid + [j] if right else [j] + mid + [i]
        k = max(k - 1, 0)
    return tuple(reversed(word)) if right else tuple(word)


def coeff(a, b, right=False):
    n = a + b
    return Q(
        sum(c for _, h, c, _ in sort(a, b, right) if h == 2**n - 1),
        2**n * fac(a) * fac(b),
    )


def tree_contact(t):
    if isinstance(t[0], int):
        return t
    return merge(*map(tree_contact, t))


@lru_cache(None)
def incidence(t):
    """Exponent matrix for the leading evaluation map, including all scales."""
    leaves = []
    edges = []

    def visit(s, path):
        v = tree_contact(s)
        if isinstance(s[0], int):
            leaves.append((path, v))
        else:
            if path:
                edges.append((path, v))
            visit(s[0], path + "0")
            visit(s[1], path + "1")

    visit(t, "")
    mat = [
        [-v[1], v[0]] + [det(v, w) if path.startswith(e) else 0 for e, w in edges]
        for path, v in leaves
    ]
    # Fraction-free elimination with pivoting
    z = 1
    assert len(mat) == len(mat[0])
    for i in range(len(mat) - 1):
        r = next((r for r in range(i, len(mat)) if mat[r][i]), None)
        if r is None:
            return 0
        mat[i], mat[r] = mat[r], mat[i]
        a = mat[i][i]
        for j in range(i + 1, len(mat)):
            for k in range(i + 1, len(mat)):
                p = mat[j][k] * a - mat[j][i] * mat[i][k]
                assert p % z == 0
                mat[j][k] = p // z
        z = a
    return abs(mat[-1][-1])


def trees(a, b, m, cut=Q(0)):
    # Use the seed as the left input so the determinant is det(seed,q).
    if not a + b:
        return Q(1)
    full = 2 ** (a + b) - 1
    terms = {(0, m): 1}
    for v, mask, c, t in sort(a, b):
        if Q(v[1], v[0]) <= cut:
            continue
        for (h, r), mult in list(terms.items()):
            if h & mask:
                continue
            d = det(tree_contact(r), v)
            if not d:
                continue
            terms[h | mask, (r, t)] = terms.get((h | mask, (r, t)), 0) + mult * c * d
    n = 0
    for (h, r), mult in terms.items():
        if h == full:
            assert abs(mult) % incidence(r) == 0
            n += mult
    return Q(n, 2 ** (a + b) * fac(a) * fac(b))


def lower(a, b, m):
    # (exp A exp B)^-1, first A^-1, then B^-1
    f = Q(1)
    for k in range(a):
        f *= Q(m[0] + k - 2 * m[1], 2 * (k + 1))
    for k in range(b):
        f *= Q(2 * (m[0] + a) - m[1] - k, 2 * (k + 1))
    return f


if __name__ == "__main__":
    table = {
        (1, 1): Q(3, 4),
        (2, 1): Q(3, 8),
        (3, 1): Q(1, 16),
        (2, 2): Q(3, 8),
        (3, 2): Q(3, 8),
        (4, 2): Q(3, 32),
        (3, 3): Q(5, 16),
        (5, 2): Q(3, 128),
        (4, 3): Q(7, 16),
        (5, 3): Q(3, 16),
        (4, 4): Q(21, 64),
        (6, 3): Q(7, 128),
        (5, 4): Q(9, 16),
        (7, 3): Q(13, 1024),
        (6, 4): Q(19, 64),
        (5, 5): Q(63, 160),
    }
    for n in range(2, 11):
        for b in range(1, n // 2 + 1):
            a = n - b
            c = coeff(a, b)
            assert c == table.get((a, b), 0) == coeff(a, b, True)
            assert bool(c) == (a <= 2 * b + 1)
            for v, h, m, t in sort(a, b):
                if h == 2**n - 1:
                    assert m == incidence(t)
        print("degree", n, "two swap orders and evaluation determinants OK", flush=True)
    assert trees(0, 0, (1, 0)) == 1
    count = 0
    for m in [(-1, 1), (1, 10), (0, 1), (-3, 2), (2, 3), (-1, -1)]:
        for n in range(1, 7):
            for a in range(n + 1):
                b = n - a
                assert trees(a, b, m) == lower(a, b, m)
                count += 1
    print(
        count,
        "theta comparisons, distinct incidence determinants",
        incidence.cache_info().currsize,
    )
