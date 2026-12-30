"""Finite checks of the square class construction, with scaled height limits.

Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from collections import defaultdict
from fractions import Fraction
from math import gcd, isqrt


def quotient(x, p):
    return ((pow(x.numerator, p-1, p*p)-pow(x.denominator, p-1, p*p))//p) % p


def fractions(p, h):
    return {x for a in range(1, h+1) for b in range(1, h+1)
            if gcd(a, b) == 1 and a*b % p
            and quotient(x := Fraction(a, b), p) == 0}


def split(n):
    for k in range(isqrt(n), 0, -1):
        if n % (k*k) == 0:
            return n//(k*k), k


def verify(p, y):
    full = fractions(p, y*y)
    short = fractions(p, y)
    assert {x*t for x in short for t in short} <= full
    classes = defaultdict(dict)
    for z in full:
        a, s = split(z.numerator)
        b, t = split(z.denominator)
        r = Fraction(s, t)
        assert z == Fraction(a, b)*r*r and max(s, t) <= y
        classes[a*b].setdefault((a, b), set()).add(r)
    reps = set()
    collisions = 0
    for key, parts in classes.items():
        a, b = next(iter(parts))
        reps.add(Fraction(a, b)*next(iter(parts[a, b]))**2)
        for B in parts.values():
            assert len({quotient(z, p) for z in B}) == 1
            assert {z/w for z in B for w in B} <= full
            collisions += len(B)-1
    products = {w*v*v for w in reps for v in short}
    assert len(products) == len(reps)*len(short)
    for t in products:
        assert max(t.numerator, t.denominator) <= y**4
        assert quotient(t, p) == 0
    return len(classes), collisions, len(products)


if __name__ == '__main__':
    assert __debug__
    primes = [p for p in range(3, 70) if all(p % d for d in range(2, isqrt(p)+1))]
    data = [verify(p, 6) for p in primes+[1093, 3511]]
    classes, collisions, products = map(sum, zip(*data))
    assert collisions > 0
    print('Primes tested', len(data))
    print('Square classes', classes)
    print('Extra roots within fixed squarefree parts', collisions)
    print('Distinct products counted by prime', products)
    print('All finite assertions passed.')
