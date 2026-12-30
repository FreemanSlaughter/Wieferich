"""Exact finite checks for the reduced fractions and restricted sieve proofs.
Run with Python 3.9+ and assertions enabled. No numerical approximation to
a root of unity or a fractional cutoff is needed.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from math import comb, gcd, isqrt, prod


@lru_cache(None)
def factors(n):
    assert n >= 1
    exponents = Counter()
    d = 2
    while d*d <= n:
        while n % d == 0:
            exponents[d] += 1
            n //= d
        d += 1
    if n > 1:
        exponents[n] += 1
    return exponents


def primes(limit):
    return [n for n in range(2, limit+1) if factors(n)[n] == 1]


def quotient(n, p):
    assert n % p
    return (pow(n, p-1, p*p)-1)//p


@lru_cache(None)
def divisors(n, k):
    return prod(comb(k+e-1, e) for e in factors(n).values())


def norm2(hist):
    return sum(x*x for x in hist.values())


def primitive(p, T):
    values = {u: quotient(u, p) for u in range(1, T+1) if u % p}
    pairs = [(u, v) for u in values for v in values
             if gcd(u, v) == 1 and values[u] == values[v]]
    # Accounting for common multiples also when T >= p.
    assert norm2(Counter(values.values())) == sum(
        T//max(u, v) - T//(p*max(u, v)) for u, v in pairs)
    masks = {n: sum(1 << j for j, ell in enumerate(primes(T)) if n % ell == 0)
             for n in values}
    colors = 1 << len(primes(T))
    retained = [[(u, v) for u, v in pairs
                 if not (masks[u] & ~mask or masks[v] & mask)]
                for mask in range(colors)]
    assert sum(map(len, retained)) == sum(
        colors // (1 << len(factors(u*v))) for u, v in pairs)
    best = max(retained, key=len)
    counts = Counter({(1, 1): 1})
    for k in range(1, 5):
        nxt = Counter()
        for (x, y), count in counts.items():
            for u, v in best:
                nxt[x*u, y*v] += count
        counts = nxt
        assert sum(counts.values()) == len(best)**k
        slopes = defaultdict(list)
        for (x, y), count in counts.items():
            assert gcd(x, y) == 1 and max(x, y) <= T**k
            assert count <= divisors(x, k)*divisors(y, k)
            residue = x*pow(y, -1, p*p) % (p*p)
            assert quotient(residue, p) == 0
            slopes[residue].append((x, y))
        assert len(slopes) <= p-1
        for vectors in slopes.values():
            vectors.sort(key=lambda pair: Fraction(*pair))
            for (x, y), (a, b) in zip(vectors, vectors[1:]):
                assert a*y-x*b > 0 and (a*y-x*b) % (p*p) == 0
            assert (len(vectors)-1)*p*p <= 4*T**(2*k)
            if T**k < p:
                assert len(vectors) == 1


def gauss(p):
    # The Fourier numerator sum_n chi_h(n) e(-an/p^2) at a unit a
    # equals p e((h^p - hp q_p(a))/p^2). Test this in the cyclotomic
    # ring: a polynomial of degree < p^2 vanishes at a primitive root
    # iff its coefficients are constant in each residue class modulo p.
    m = p*p
    units = {n: quotient(n, p) for n in range(m) if n % p}
    assert Counter(units.values()) == Counter({c: p-1 for c in range(p)})
    for h in range(1, p):
        for a in range(m):
            coeff = [0]*m
            for n, c in units.items():
                coeff[(h*p*c-a*n) % m] += 1
            if a % p:
                coeff[(pow(h, p, m)-h*p*units[a]) % m] -= p
            assert coeff[p:] == coeff[:-p]
    # Gram matrix of additive coefficients after multiplying by p.
    for h in range(1, p):
        for j in range(1, p):
            coeff = [0]*m
            for c in units.values():
                coeff[(h**p-j**p-(h-j)*p*c) % m] += 1
            if h == j:
                coeff[0] -= p*(p-1)
            assert coeff[p:] == coeff[:-p]
    return (p-1)*m


def spacing(Q):
    # Cross-check the nearest-frequency test against its signed CRT
    # parametrization, then compare with the unrestricted fiber count.
    block = [p for p in primes(Q) if 2*p > Q]
    units = {p: {a: quotient(a, p) for a in range(p*p) if a % p}
             for p in block}
    M = isqrt(isqrt(Q**5))
    hits = 0
    for p in block:
        near = Counter()
        aux = Counter()
        left = Counter(quotient(m, p) for m in range(-M, M+1) if m % p)
        right = Counter()
        for q in block:
            denominator = p*p*q*q
            exact = set()
            for a, c in units[p].items():
                for b in units[q]:
                    residue = (a*q*q-b*p*p) % denominator
                    m = residue if 2*residue <= denominator else residue-denominator
                    if m**4 * Q**11 <= denominator**4:
                        near[c] += 1
                        exact.add((a, b))
            if q == p:
                assert exact == {(a, a) for a in units[p]}
                continue
            hits += len(exact)
            via_crt = set()
            shift = 2*quotient(q, p) % p
            right[shift] += 1
            for m in range(-M, M+1):
                if m % p == 0:
                    continue
                c = (quotient(m, p)-shift) % p
                aux[c] += 1
                if m % q and m**4 * Q**11 <= denominator**4:
                    a = m*pow(q*q, -1, p*p) % (p*p)
                    b = -m*pow(p*p, -1, q*q) % (q*q)
                    assert units[p][a] == c
                    via_crt.add((a, b))
            assert via_crt == exact
        x, y = sum(left.values()), sum(right.values())
        for c in range(p):
            assert near[c] <= (p-1) + aux[c]
            assert aux[c] == sum(left[(c+d) % p]*right[d] for d in right)
            assert (p*aux[c]-x*y)**2 <= (p*norm2(left)-x*x)*(p*norm2(right)-y*y)
    return hits


def weights(T, K):
    # t = 1,3,5 makes all weights integral.
    for t in (1, 3, 5):
        w = {n: divisors(n, K)**((t-1)//2) for n in range(1, T+1)}
        for n in w:
            assert divisors(n, K)**t <= divisors(n, K**t)
        a = Counter({1: 1})
        for _ in range(K):
            nxt = Counter()
            for m, value in a.items():
                for n in w:
                    assert divisors(m*n, K) <= divisors(m, K)*divisors(n, K)
                    nxt[m*n] += value*w[n]
            a = nxt
        assert sum(a.values()) == sum(w.values())**K
        assert norm2(a) <= sum(divisors(n, K)**t for n in w)**K
        for p in (17, 31, 1093, 3511):
            assert T < p
            base, products = Counter(), Counter()
            for n in w:
                base[quotient(n, p)] += w[n]
            for n in a:
                products[quotient(n, p)] += a[n]
            W = sum(w.values())
            assert 0 <= (p*norm2(base)-W*W)**K <= (
                p**(K-1)*(p*norm2(products)-W**(2*K)))


def adaptive(p, T, K):
    """Split by the supported parts, then test the residual product weights."""
    def pairs(X):
        classes = defaultdict(list)
        for n in range(1, X+1):
            if n % p:
                classes[quotient(n, p)].append(n)
        return [(u, v) for group in classes.values() for u in group
                for v in group if gcd(u, v) == 1]

    def weight(u, v):
        return Fraction(1, divisors(u, K)*divisors(v, K))

    small = pairs(T)
    Z = sum(weight(u, v) for u, v in small)
    masks = {n: sum(1 << i for i, ell in enumerate(primes(T)) if n % ell == 0)
             for n in range(1, T+1)}
    tests, shifts = 0, 0
    for U, V in pairs(min(p, 100)):
        S = set(factors(U*V))

        def supported(n):
            return prod(ell**e for ell, e in factors(n).items() if ell in S)

        groups = defaultdict(dict)
        for u, v in small:
            a, b = supported(u), supported(v)
            x, y = u//a, v//b
            assert gcd(U*V, x*y) == gcd(x, y) == 1
            groups[a, b][x, y] = weight(x, y)
            assert (quotient(x, p)-quotient(y, p)-quotient(b, p)+quotient(a, p)) % p == 0
            shifts += int(a*b > 1)
        mass = {key: sum(group.values()) for key, group in groups.items()}
        assert Z == sum(weight(a, b)*val for (a, b), val in mass.items())
        assert max(mass.values())*Fraction(K-1, K-2)**(2*len(S)) >= Z
        for (a, b), group in groups.items():
            # Check every class, including classes with nonzero quotient shift.
            retained = [{(x, y): w for (x, y), w in group.items()
                         if not (masks[x] & ~mask or masks[y] & mask)}
                        for mask in range(1 << len(primes(T)))]
            best = max(retained, key=lambda z: sum(z.values()))
            counts = Counter({(1, 1): 1})
            for k in range(1, min(3, K)+1):
                nxt = Counter()
                for (s, t), value in counts.items():
                    for (x, y), w in best.items():
                        nxt[s*x, t*y] += value*w
                counts = nxt
                assert sum(counts.values()) == sum(best.values())**k
                for (x, y), w in counts.items():
                    assert 0 < w <= 1 and gcd(U*x, V*y) == 1
                    assert (quotient(U*x, p)-quotient(V*y, p)
                            - k*(quotient(b, p)-quotient(a, p))) % p == 0
                tests += 1
    return tests, shifts


def constants():
    # Work in Q(sqrt(65)), with a + b sqrt(65) represented by (a, b).
    def mul(x, y):
        a, b = x
        c, d = y
        return (a*c+65*b*d, a*d+b*c)

    def linear(a, b, x):
        return a+b*x[0], b*x[1]

    d0 = (Fraction(-1, 2), Fraction(1, 10))
    nu = (Fraction(7, 4), Fraction(-1, 20))
    B = (Fraction(-5, 2), Fraction(1, 2))
    assert mul(d0, linear(5, 5, d0)) == (2, 0)
    assert mul(linear(6, 5, d0), linear(-1, 1, nu)) == linear(2, 2, d0)
    assert linear(3, -2, nu) == d0
    assert mul(B, linear(2, -1, nu)) == (1, 0)
    beta = Fraction(10, 19)
    assert 2*(1-beta)*Fraction(2, 36) == 2*beta-1
    assert 1 + Fraction(2, 3)*(1-Fraction(2, 3)) == Fraction(11, 9)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled.')
    cases = 0
    for p in primes(43)[1:] + [1093, 3511]:
        for T in (4, 7, 10, 13):
            primitive(p, T)
            cases += 4
    print('Primitive product checks (p,T,k):', cases)
    print('Exact additive Fourier coefficients:', sum(gauss(p) for p in primes(17)[1:]))
    print('Ordered nearby frequencies at distinct primes:',
          sum(spacing(Q) for Q in (8, 12, 17, 23, 31)))
    for T in (4, 8, 12, 16):
        for K in (2, 3, 4):
            weights(T, K)
    print('Weighted convolution checks (T,K,t):', 4*3*3)
    cases = [adaptive(p, T, K) for p in (11, 13, 17, 29, 31, 43, 1093, 3511)
             for T in (3, 6, 10) for K in (3, 4, 5)]
    tests, shifts = map(sum, zip(*cases))
    assert shifts > 0
    print('Residual product checks across all classes:', tests)
    print('Pairs with a nontrivial supported part:', shifts)
    constants()
    print('Exponent identities checked exactly over Q(sqrt(65)).')
    print('All finite assertions passed. Asymptotic estimates require the proofs.')
