"""Check Example D.5 by exact binomial powers without BCH.

Keep repeated letters in the free algebra through weight seven.
Letters of weight >= 4 represent arbitrary higher terms of the two logs.
"""
from fractions import Fraction as Q
from math import factorial

weights = {"U": 2, "V": 3, **{f"{s}{n}": n for s in "UV" for n in range(4, 8)}}
one = {(): Q(1)}


def add(left, right, factor=1):
    result = dict(left)
    for word, value in right.items():
        result[word] = result.get(word, 0) + factor * value
    return {word: v for word, v in result.items() if v}


def mul(left, right):
    result = {}
    for a, u in left.items():
        for b, v in right.items():
            if sum(weights[i] for i in a + b) <= 7:
                result[a + b] = result.get(a + b, 0) + u * v
    return {word: v for word, v in result.items() if v}


def series(delta, coeff):
    result = term = one
    for n in range(1, 4):  # Four factors have weight at least eight.
        term = mul(term, delta)
        result = add(result, term, coeff(n))
    return result


def exponential(letter):
    log = {(s,): Q(1) for s in weights if s.startswith(letter)}
    return series(log, lambda n: Q(1, factorial(n)))


def power(g, c):
    def binomial(n):
        value = Q(1)
        for j in range(n):
            value *= Q(c - j, j + 1)
        return value

    return series(add(g, one, -1), binomial)


def mix(g, h, c):
    return mul(g, power(mul(power(g, -1), h), c))


def act(word, x, y):
    # Apply operators right to left and extract the coefficient of all labels.
    coeff = Q(factorial(4) * factorial(3))
    dx, dy = x, y
    for letter in reversed(word):
        k, scale = {"U": (1, Q(1)), "V": (2, Q(-1, 8))}[letter]
        coeff *= scale * (2 * dx - (k + 1) * dy)
        dx, dy = dx + k, dy + 1
    assert (dx, dy) == (x + 4, y + 3)
    return coeff


if __name__ == "__main__":
    slopes = {Q(v + 1, u + 1) for u in range(8) for v in range(8 - u)}
    assert slopes.isdisjoint([Q(11, 10), Q(13, 20), Q(7, 10)])
    low = {Q(v + 1, u + 1) for u in range(4) for v in range(4 - u) if u + v}
    assert {r for r in low if Q(7, 10) < r < Q(11, 10)} == {Q(1)}
    assert {r for r in low if Q(13, 20) < r < Q(7, 10)} == {Q(2, 3)}
    g, h = exponential("U"), exponential("V")
    left = mix(mix(g, h, Q(1, 2)), one, Q(1, 3))
    right = mix(g, mix(h, one, Q(1, 2)), Q(2, 3))
    defect = add(mul(left, power(right, -1)), one, -1)
    assert defect == {tuple(w): Q(n, 216) for w, n in
                      [("UUV", -1), ("UVU", 2), ("VUU", -1)]}
    for x, y in [(1, 0), (0, 1), (3, 4)]:
        assert sum(c * act(w, x, y) for w, c in defect.items()) == Q(4*x - 5*y, 3)
    print("Example D.5 verified: t_J X_{4,3}/3. Coefficients on x and y: 4/3, -5/3.")
