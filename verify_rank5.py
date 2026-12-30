"""Rational enclosures for the bilateral operator in Section 2 of base5.tex."""
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import permutations, product
from math import prod


@dataclass(frozen=True)
class Interval:
    low: F
    high: F

    def __add__(self, other):
        if not isinstance(other, Interval):
            other = Interval(F(other), F(other))
        return Interval(self.low+other.low, self.high+other.high)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.high, -self.low)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        if not isinstance(other, Interval):
            other = Interval(F(other), F(other))
        endpoints = [x*y for x, y in product((self.low,self.high),(other.low,other.high))]
        return Interval(min(endpoints), max(endpoints))

    __rmul__ = __mul__

    def __truediv__(self, other):
        assert other.low * other.high > 0
        return self * Interval(1/other.high, 1/other.low)

    def inside(self, outer):
        return outer.low < self.low <= self.high < outer.high


def thousandths(a, b):
    return Interval(F(a,1000), F(b,1000))


def boundary_limit(r, j):
    u = 100+r
    partial = sum(sign*F(10*d,h)**j
                  for d,sign in [(5,1), (6,-1)]
                  for e in [-1,1]
                  for h in range((u*d+10*e-1)%(10*d)+1, u*d, 10*d))
    error = F(j,30)/(F(u,10)+F(1,6))**(j+1)
    return Interval(partial-error, partial)


def arctan_reciprocal(n):
    # Consecutive partial sums of the alternating series.
    a = sum(F((-1)**k, (2*k+1)*n**(2*k+1)) for k in range(8))
    return Interval(a, a+F(1,17*n**17))


# Machin's identity, followed by the fifth-root-of-unity formulas.
pi = Interval(F('3.14159'), F('3.14160'))
assert (16*arctan_reciprocal(5)-4*arctan_reciprocal(239)).inside(pi)
root5 = Interval(F('2.236'), F('2.237'))
assert root5.low**2 < 5 < root5.high**2
cosine = thousandths(308,310)
assert ((root5-1)*F(1,4)).inside(cosine)
sine = {2:thousandths(587,589), 4:thousandths(950,952)}
sine[6] = sine[4]
for key, sign in [(2,-1), (4,1)]:
    w = sine[key]
    assert ((sign*root5+5)*F(1,8)).inside(Interval(w.low**2,w.high**2))

limits = {1:(-394,-392), 3:(2371,2374), 5:(271,274), 7:(89,91), 9:(-4959,-4957)}
c = {r:thousandths(*bounds) for r,bounds in limits.items()}
d = thousandths(1919,1921)
for r in c:
    assert boundary_limit(r,1).inside(c[r])
assert boundary_limit(5,2).inside(d)

matrix = []
for r,derivative,k in [(3,False,11), (7,False,11), (5,False,-2), (5,True,-2)]:
    row = []
    for b in [1,9]:
        h = pi / (sine[abs(r-b)]*(1 if r>b else -1))
        entry = -h*h*cosine if derivative else h
        row.extend([k*entry, entry*(c[r]-c[b])-d*int(derivative)*h])
    matrix.append(row)


def term(perm):
    parity = sum(a>b for i,a in enumerate(perm) for b in perm[i+1:])
    return (-1)**parity*prod(matrix[i][j] for i,j in enumerate(perm))


det = sum(term(perm) for perm in permutations(range(4)))
assert det.inside(Interval(F(-659405), F(-628928)))
print('All rational enclosures passed. Determinant lies in (-659405, -628928).')
