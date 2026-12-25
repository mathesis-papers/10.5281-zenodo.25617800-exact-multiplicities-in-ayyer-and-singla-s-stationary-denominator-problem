"""Exact symbolic checks for products of residue rings."""
from itertools import combinations, product
from math import gcd, prod
import sympy as s

X = s.Symbol("X")


def check(moduli):
    points = list(product(*(range(m) for m in moduli)))
    n = len(points)
    index = dict(zip(points, range(n)))
    counts = s.zeros(n)
    for i, y in enumerate(points):
        for r in points:
            x = tuple(a*b % m for a,b,m in zip(y,r,moduli))
            counts[index[x],i] += 1
    # Addition sends each input to each output once.
    M = n*s.eye(n) - (1-X)*counts
    sol = M.inv(method="DM") * (X*s.ones(n,1))
    masses = [s.cancel(v) for v in sol]
    assert s.cancel(sum(masses)-1) == 0
    den = s.Poly(1,X,domain=s.ZZ)
    for v in masses:
        den = den.lcm(s.Poly(v.as_numer_denom()[1],X,domain=s.ZZ))
    factors = [pair for m in moduli for pair in s.factorint(m).items()]
    powers = {}
    primitive = {}
    printed = 1
    for size in range(1,len(factors)+1):
        for subset in combinations(factors,size):
            m = prod(p for p,e in subset)
            u = prod(p-1 for p,e in subset)
            c = s.Rational(u,m)
            powers[c] = max(powers.get(c,0),1+sum(e-1 for p,e in subset))
            L = m-u+u*X
            printed *= L
            primitive[c] = L/gcd(m,u)
    expected = prod((X+1/c-1)**e for c,e in powers.items())
    assert den.monic() == s.Poly(expected,X,domain=s.QQ)
    scale = prod(p**(e-1) for p,e in factors)
    g = gcd(prod(p for p,e in factors),prod(p-1 for p,e in factors))
    integral = scale*g*prod(primitive[c]**e for c,e in powers.items())
    assert den == s.Poly(integral,X,domain=s.ZZ)
    if moduli == (30,):
        assert s.cancel(printed/integral)==4
    print(moduli, s.factor(den.as_expr()))


for m in [*range(1,17),18,24,30,36]:
    check((m,))
for rings in [(2,2),(2,4),(4,4),(2,2,3),(2,8),(3,9),(2,2,4)]:
    check(rings)
