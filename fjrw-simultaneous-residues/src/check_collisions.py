"""Two simultaneous double poles in Corollary 4.7. Run with sage -python -B."""
from sage.all import GF, PolynomialRing
from check_residue_fibers import length


def two_pairs(p, s, a, b):
    R = PolynomialRing(GF(p), "x,y", order="degrevlex")
    x, y = R.gens()
    N = x**a*y**b
    L = s + a + b + 3
    eq = [u**(L-1)*(L*(u-v)-2*u)-q*N*(u-v)**3
          for u, v, q in [(x, y, 13), (y, x, 29)]]
    count = length(R, x*y*(x-y), eq)
    assert count == s*L
    return count


if __name__ == "__main__":
    for p in [1009, 10007]:
        for s, a, b in [(2, 0, 0), (2, 1, 2), (4, 0, 0), (6, 2, 4)]:
            print("Two pairs", p, s, a, b, two_pairs(p, s, a, b))
