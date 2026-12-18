"""Exact ordinary and labelled coefficients of the two reduced potentials.

Example: python3 reduced.py 4 4 1,0,1,4 0,1,1,1
Each argument after r,s gives a,b,d and an optional positive multiplicity.
Only the standard library is needed.
"""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import factorial, prod
from typing import NamedTuple


class Coefficient(NamedTuple):
    profile: tuple[int, int] | None
    ordinary: Q
    labelled: Q


def coefficients(r, s, labels, *, maximum=False):
    """Return the coefficient of the full nonempty multiset, with its x,y powers.

    labels is an iterable of triples (first twist, second twist, descendent degree).
    maximum=False selects the minimum x-exponent, maximum=True the maximum.
    For a multiset without a balanced profile both coefficients vanish.
    """
    counts = Counter(tuple(x) for x in labels)
    if r < 2 or s < 2 or not counts:
        raise ValueError("Use r,s >= 2 and at least one label.")
    for a, b, d in counts:
        if not (0 <= a <= r - 2 and 0 <= b <= s - 2 and d >= 0):
            raise ValueError(f"Label {(a, b, d)} is outside the twist or degree range.")
    types = list(counts)
    full = tuple(counts.values())
    zero = (0,) * len(full)

    @cache
    def moment(u, v):
        return prod(
            (Q(j + 1, h) for n, h in [(u, r), (v, s)] for j in range(n % h, n, h)),
            start=Q(1),
        )

    # Ordinary series E=exp(-(W-W0)). Differentiate in one active type.
    # In P=E_m+C_m z^beta every contribution is already known.
    E = {zero: {(0, 0): Q(1)}}
    C = {}
    for m in product(*(range(c + 1) for c in full)):
        if m == zero:
            continue
        i = next(i for i, n in enumerate(m) if n)
        P = defaultdict(Q)
        for k in product(*(range(int(j == i), n + 1) for j, n in enumerate(m))):
            if k == m or k not in C:
                continue
            x, y, value = C[k]
            c = -Q(k[i], m[i]) * value
            tail = tuple(a - b for a, b in zip(m, k))
            for (u, v), w in E[tail].items():
                P[x + u, y + v] += c * w
        A, B, D = (sum(q * t[j] for q, t in zip(m, types)) for j in range(3))
        N = 1 + A // r + B // s + D - sum(m)
        if N >= 0:
            x = A % r + (r * N if maximum else 0)
            y = B % s + (0 if maximum else s * N)
            target = (-1) ** (D + 1) if sum(m) == 1 else 0
            value = (sum(c * moment(*uv) for uv, c in P.items()) - target) / moment(
                x, y
            )
            C[m] = (x, y, value)
            P[x, y] -= value
        # Inadmissible supports have no equation, but can contribute to E.
        E[m] = {uv: c for uv, c in P.items() if c}
    if full not in C:
        return Coefficient(None, Q(0), Q(0))
    x, y, value = C[full]
    return Coefficient((x, y), value, value * prod(factorial(m) for m in full))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("r", type=int)
    parser.add_argument("s", type=int)
    parser.add_argument("labels", nargs="+", metavar="a,b,d[,multiplicity]")
    args = parser.parse_args()
    labels = []
    try:
        for token in args.labels:
            row = tuple(map(int, token.split(",")))
            if len(row) not in (3, 4) or (len(row) == 4 and row[3] < 1):
                raise ValueError(
                    "Specify a,b,d with an optional positive multiplicity."
                )
            labels.extend([row[:3]] * (row[3] if len(row) == 4 else 1))
        for maximum in (False, True):
            c = coefficients(args.r, args.s, labels, maximum=maximum)
            if c.profile is None:
                print("No balanced profile. Both coefficients vanish.")
                return
            print(
                "maximum" if maximum else "minimum",
                "profile",
                c.profile,
                "ordinary",
                c.ordinary,
                "labelled",
                c.labelled,
            )
    except ValueError as err:
        parser.error(str(err))


if __name__ == "__main__":
    main()
