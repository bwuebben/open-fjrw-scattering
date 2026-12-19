"""Check the two exceptional specializations in Proposition 4.1."""
import sympy as s

z, w, h, k, epsilon = s.symbols("z w h k epsilon")
r = 1 - epsilon
num = (z-r*h)*(z-r*k)
den = (1-r*z/h)*(1-r*z/k)
lhs = num*(1-r*w) + h*k*den*(w-r)
assert s.cancel(lhs.subs(epsilon,0)) == 0
coefficient = s.diff(lhs, epsilon).subs(epsilon,0)
pole_sum = (z+h)/(z-h)+(z+k)/(z-k)
expected = (z-h)*(z-k)*((1-w)*pole_sum+1+w)
assert s.cancel(coefficient-expected) == 0
limit_map = s.cancel((pole_sum+1)/(pole_sum-1))
sym = s.cancel(limit_map.subs({h:s.I, k:-s.I}))
assert s.cancel(sym-(1-3*z*z)/(3-z*z)) == 0
composition = s.cancel(sym.subs(z,sym)-z)
fixed = s.Poly(s.fraction(composition)[0], z)
assert fixed.degree()==5
print("Wall specialization and symmetric fixed scheme of length five verified.")
