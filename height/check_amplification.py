"""Verify the finite Fourier weight identities from amplification.tex."""
from fractions import Fraction
from math import prod
from itertools import combinations


def primes(n):
    ans = []
    for p in range(2, n+1):
        if n % p == 0:
            ans.append(p)
            while n % p == 0:
                n //= p
    return ans


def weight(x, ell):
    n = x.denominator
    h = 1
    while n % ell == 0:
        h *= ell
        n //= ell
    if h == 1:
        return Fraction(0)
    u = x.numerator * pow(n, -1, h) % h
    qs = primes(n)
    phi = (n//prod(qs))*prod(q-1 for q in qs)
    s = 0
    for j in range(len(qs)+1):
        for ps in combinations(qs, j):
            t = n*u*pow(prod(ps), -1, h) % h
            s += (-1)**j*((t == 1) + (t == h-1))
    return Fraction(s, 2*phi)


def check(modulus):
    factors = primes(modulus)
    for ell in factors:
        a = [weight(Fraction(i, modulus), ell) for i in range(modulus)]
        assert a[0] == 0
        assert a[1:] == a[:0:-1]
        for q in factors:
            for i in range(0, modulus, q):
                assert sum(a[i//q::modulus//q]) == (a[i] if i else int(q == ell))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    moduli = list(range(2, 400)) + [900, 980, 1000, 3150]
    for m in moduli:
        check(m)
    print("Fourier identities verified for", len(moduli), "moduli.")
