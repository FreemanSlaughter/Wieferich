"""Finite checks for switching and projecting exact orders.

Freeman Slaughter, University of South Florida, fslaughter@usf.edu
Uses only integer and rational arithmetic. No asymptotic claim is tested.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import gcd, lcm, isqrt


def divisors(n):
    return [i for i in range(1, n+1) if n % i == 0]


def prime(n):
    return n > 1 and all(n % d for d in range(2, isqrt(n)+1))


def switch(p, row0, row1):
    d, u, v, w, z = row0
    d1, u1, v1, w1, z1 = row1
    assert (u*w, v*z) == (u1*w1, v1*z1)
    c, g = gcd(u, u1), gcd(v, v1)
    a, b, e, f = u//c, u1//c, v//g, v1//g
    i, h = w//b, z//f
    assert (w, w1, z, z1) == (b*i, a*i, f*h, e*h)
    assert gcd(a*f, b*e) == 1
    residue = a*f*pow(b*e, -1, p*p) % (p*p)
    assert pow(residue, lcm(d, d1), p*p) == 1
    assert gcd(c*i, g*h) <= gcd(u*w, v*z)
    return int(d != d1)


def check_projection(p):
    p2 = p*p
    classes = {pow(n, p, p2) for n in range(1, p)}
    order = {x: next(d for d in divisors(p-1) if pow(x, d, p2) == 1)
             for x in classes}
    rows = defaultdict(list)
    # Use heights below p to obtain nontrivial finite examples.
    for u, v in product(range(1, p), repeat=2):
        if gcd(u, v) != 1:
            continue
        r = u*pow(v, -1, p2) % p2
        if r in order:
            rows[order[r]].append((u, v, r))
    tests = Counter()
    for k in divisors(p-1):
        products = defaultdict(list)
        predicted = F(0)
        for d, group in rows.items():
            if d % k:
                continue
            predicted += F(len(group)**2 * k, d)
            for (u, v, a), (z, w, b) in product(group, repeat=2):
                if pow(a, k, p2) == pow(b, k, p2):
                    assert pow(u*w, k, p2) == pow(v*z, k, p2)
                    products[u*w, v*z].append((d, u, v, w, z))
        assert sum(map(len, products.values())) >= predicted
        tests['projections'] += 1
        for group in products.values():
            for row0, row1 in product(group, repeat=2):
                tests['switches'] += 1
                tests['across orders'] += switch(p, row0, row1)
    return tests


def root_sieve(a, y, z, bound):
    primes = [n for n in range(2, z+1) if prime(n)]
    root_counts = {p: (p <= y) + (a % p != 0) for p in primes}
    active = [p for p in primes if root_counts[p]]
    assert all(root_counts[p] < p for p in active)
    f, h, mu = {1: F(1)}, {1: F(1)}, {1: 1}
    for p in active:
        w = root_counts[p]
        for d in list(f):
            if d*p <= bound:
                f[d*p] = f[d]*F(w, p)
                h[d*p] = h[d]*F(w, p-w)
                mu[d*p] = -mu[d]
    G = sum(h.values())
    weights = {d: sum(mu[r//d]*mu[r]*h[r] for r in h if r % d == 0)/(G*f[d])
               for d in f}
    assert weights[1] == 1 and all(abs(weights[d]) <= d for d in f)
    assert sum(weights[d]*weights[e]*f[d]*f[e]/f[gcd(d, e)]
               for d in f for e in f) == 1/G


if __name__ == '__main__':
    assert __debug__
    tests = Counter()
    for p in range(3, 160, 2):
        if prime(p):
            tests.update(check_projection(p))
    assert tests['across orders'] > 0
    for x in product((2, 6, 10, 18, 30, 66), (3, 5, 7), (11, 17, 23), (8, 15, 36)):
        root_sieve(*x)
        tests['two-level sieves'] += 1
    for name, count in sorted(tests.items()):
        print(name, count)
    print('All finite assertions passed.')
