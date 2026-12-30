"""Finite checks of identities in uniform.tex. Use Python 3.9+ with assertions."""
from collections import Counter
from functools import lru_cache
from itertools import product
from math import gcd, isqrt, log


@lru_cache(None)
def factors(n):
    assert n >= 1
    d = 2
    counts = {}
    while d*d <= n:
        while n % d == 0:
            counts[d] = counts.get(d, 0) + 1
            n //= d
        d += 1 if d == 2 else 2
    if n != 1:
        counts[n] = 1
    return counts


def prime(n):
    return n > 1 and factors(n) == {n: 1}


def quotient(n, p):
    assert n % p
    return (pow(n, p - 1, p*p)-1)//p


def norm2(mass):
    return sum(x*x for x in mass.values())


def energy(p, H, k):
    # Integer version of the orthogonality and discrepancy identities.
    assert H < p
    Z = Counter(quotient(n, p) for n in range(1, H+1))
    C = norm2(Z)
    M = Counter({0: 1})
    coeff = Counter({1: 1})
    for _ in range(k):
        nxt, poly = Counter(), Counter()
        for c, x in M.items():
            for d, y in Z.items():
                nxt[(c+d) % p] += x*y
        for n, x in coeff.items():
            for j in range(1, H+1):
                poly[n*j] += x
        M, coeff = nxt, poly
    projected, residue1, residue2 = Counter(), Counter(), Counter()
    for n, x in coeff.items():
        projected[quotient(n, p)] += x
        residue1[n % p] += x
        residue2[n % (p*p)] += x
    assert projected == M
    N = H**k
    assert sum(M.values()) == sum(coeff.values()) == N
    E = p*p*norm2(residue2) - p*norm2(residue1)
    # (C-H^2/p)^k <= sum_c (M(c)-N/p)^2 <= (p-1) E / p^2.
    variance = p*norm2(M)-N*N
    assert 0 <= (p*C-H*H)**k <= variance*p**(k-1)
    assert p*variance <= (p-1)*E
    if quotient(2, p) == 0:
        assert C >= 3*H-2*bin(H).count('1')
    for a in range(2, H+1):
        if quotient(a, p) == 0:
            v = a
            count = 0
            while v <= H:
                assert quotient(v, p) == 0
                count += H//v
                v *= a
            assert C >= H+2*count


def primitive_polynomials(K):
    # (constant, linear, quadratic), positive leading coefficient.
    for a, h, j in product(range(-K,K+1), repeat=3):
        if not a or gcd(a,h,j) != 1:
            continue
        if j == 0 and h > 0:
            yield a,h,j
        if j > 0:
            disc = h*h-4*j*a
            if disc < 0 or isqrt(disc)**2 != disc:
                yield a,h,j


def lifted_model(p, pattern):
    S = int(log(2*p)**(5/3))
    K = int(log(2*p)**(1/3))
    assert K == 2 and S > K
    # Select a private prime for each polynomial, verifying uniqueness directly.
    data = []
    used = Counter()
    for a,h,j in primitive_polynomials(K):
        n = a+p*(h+j*p)
        large = [q for q in factors(abs(n)) if q > S]
        data.append((a,h,n,large))
        used.update(large)
    if any(not any(used[q] == 1 for q in row[-1]) for row in data):
        return 0
    values = {q: pattern for q in range(2,S+1) if prime(q)}

    def f(n):
        assert n % p
        return sum(v*values.get(q, quotient(q,p))
                   for q,v in factors(abs(n)).items()) % p

    for a,h,n,large in data:
        q = next(q for q in large if used[q] == 1)
        exponent = factors(abs(n))[q]
        adjustment = (f(a)-h*pow(a,-1,p)-f(n))*pow(exponent,-1,p)
        values[q] = (quotient(q,p)+adjustment) % p
    checks = 0
    for a,h,j in product(range(-K,K+1), repeat=3):
        if a:
            assert f(a+p*(h+j*p)) == (f(a)-h*pow(a,-1,p)) % p
            checks += 1
    assert f(2) == pattern
    return checks


if __name__ == '__main__':
    cases = 0
    for p in [n for n in range(17, 310) if prime(n)]+[1093,3511,20771,40487]:
        for H in [8, 16, 32, 64]:
            if H < p:
                for k in (1,2,3):
                    energy(p,H,k)
                    cases += 1
    print('Collision and discrepancy checks (p,H,k):',cases)
    models, lifts = 0,0
    for p in range(4001,8000,2):
        if not prime(p):
            continue
        for pattern in (0,1):
            count = lifted_model(p,pattern)
            if count:
                lifts += count
                models += 1
        if models >= 20:
            break
    assert models == 20 and lifts == 2000
    print('Comparison maps checked:',models,'short lift tests:',lifts)
    print('All finite assertions passed. Asymptotic estimates require the proofs.')
