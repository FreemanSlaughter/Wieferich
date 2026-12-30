"""Finite checks for Small ratios and the Fermat quotient moment.

Freeman Slaughter, University of South Florida, fslaughter@usf.edu
The scaled examples test the exact combinatorial steps, not the asymptotics.
"""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, isqrt


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n)+1))


def q(n, p):
    assert n % p
    return (pow(n, p-1, p*p)-1)//p


def residue(f, p):
    return f.numerator*pow(f.denominator, -1, p*p) % (p*p)


def kernel(p, z):
    return {Fraction(u, v) for u, v in product(range(1, z+1), repeat=2)
            if gcd(u, v) == 1 and q(u, p) == q(v, p)}


def check_products(p, t, z, m):
    assert t*z < p and m <= z
    small = kernel(p, z)
    primes = [n for n in range(z+1, t+1) if prime(n)]
    values = Counter(a*b for a, b in product(primes, repeat=2))
    by_sum = Counter((q(a, p)+q(b, p)) % p for a, b in product(primes, repeat=2))
    by_q = Counter()
    for n, w in values.items():
        assert w <= 2
        by_q[q(n, p)] += w
    assert by_sum == by_q
    by_diff = Counter((q(a, p)-q(b, p)) % p for a, b in product(primes, repeat=2))
    assert sum(n*n for n in by_q.values()) == sum(n*n for n in by_diff.values())
    representatives = {}
    for a in primes:
        for b in primes:
            if a == b:
                continue
            for i, j in product(range(1, m+1), repeat=2):
                u, v = a*i, b*j
                if max(u, v) <= t and gcd(u, v) == 1 and q(u, p) == q(v, p):
                    representatives.setdefault((a, b), Fraction(u, v))
    expanded = set()
    for (a, b), f in representatives.items():
        for s in small:
            g = f*s
            assert g.numerator % a == 0 and g.denominator % b == 0
            r = residue(g, p)
            assert q(r, p) == 0 and r not in expanded
            expanded.add(r)
    assert len(expanded) == len(small)*len(representatives) <= p-1
    return [len(small), len(representatives), len(expanded)]


def check_energy(p):
    # Test two sets with no internal cancellation but possible cross cancellation.
    a = {x for x in kernel(p, 30) if x.numerator % 2 and
         x.denominator & (x.denominator-1) == 0}
    b = {1/x for x in a}
    def energy(x, y):
        return sum(n*n for n in Counter(u*v for u in x for v in y).values())
    assert energy(a, b)**2 <= energy(a, a)*energy(b, b)
    assert len({u*v for u in a for v in b})*energy(a, b) >= (len(a)*len(b))**2
    return len(a)


if __name__ == "__main__":
    assert __debug__
    results = []
    for p in list(filter(prime, range(83, 601)))+[1093, 3511]:
        z = 8
        results.append(check_products(p, (p-1)//z, z, 6))
        check_energy(p)
    print("Primes tested including 1093 and 3511", len(results))
    print("Total representative prime pairs", sum(row[1] for row in results))
    print("Total distinct products counted separately by prime", sum(row[2] for row in results))
    print("1093 and 3511 [small ratios, representatives, products]", *results[-2:])
    assert any(s > 1 and n > 0 for s, n, _ in results)
    print("All finite assertions passed.")
