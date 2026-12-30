"""Finite checks for the twisted moments and variance in orders.tex.

Freeman Slaughter, University of South Florida, fslaughter@usf.edu
The coset phase sums and the Poisson and Parseval checks use floating point.
"""
from cmath import exp as cexp
from math import exp, gcd, hypot, isclose, log, pi, sqrt
from verify_switch import divisors, prime

EULER = 0.5772156649015329


def e(x):
    return cexp(2j*pi*x)


def q(n, p):
    return (pow(n, p-1, p*p)-1)//p


def exponents(p):
    for g in range(2, p):
        if all(pow(g, d, p) != 1 for d in divisors(p-1) if d < p-1):
            return {pow(g, i, p): i for i in range(p-1)}
    raise AssertionError("No generator")


def theta_check(p, ind):
    ntests = 0
    for a in range(p-1):
        parity = a % 2
        for b in (1, p-1):
            # Unit character defined by a twist and a nonzero quotient index.
            def theta(y):
                return sum(e((ind[n % p]*a % (p-1))/(p-1) + (q(n, p)*b % p)/p)
                           * (n*y)**parity * exp(-(n*y)**2)
                           for n in range(1, 1+int(10/y)) if n % p)
            for t in (0.55, 1.7):
                y = t*sqrt(pi)/p
                assert isclose(abs(theta(y)), abs(theta(pi/(p*p*y)))/t,
                               abs_tol=2e-11, rel_tol=2e-11)
                ntests += 1
    return ntests


def projected(p, ind):
    ntests = 0
    for d in divisors(p-1):
        if d % 2:
            continue
        for a in (0, 1):
            for x in range(1, p*p):
                if x % p == 0:
                    continue
                # Sum the order-p factor by exact orthogonality.
                rx = ind[x % p]
                v = (sum(e(((a+j)*rx % (p-1))/(p-1)) for j in range(0, p-1, d))
                     * d/(p-1) if q(x, p) == 0 else 0)
                expected = e(a*rx/(p-1)) if pow(x, d, p*p) == 1 else 0
                assert abs(v-expected) < 5e-13
                ntests += 1
    return ntests


def parseval(p, ind):
    cutoff = exp(EULER/2)*p/sqrt(4*pi)
    residues = {}
    for v in range(1, int(cutoff)+1):
        # For the small test primes enumerate every numerator directly.
        for u in range(1, int(cutoff)+1):
            r = hypot(u, v)
            if r > cutoff or gcd(u, v) != 1 or u == v or q(u, p) != q(v, p):
                continue
            k = (ind[u]-ind[v]) % ((p-1)//2)
            assert k and k not in residues
            residues[k] = sqrt(2)/r*log(cutoff/r)/log(p)
    values = [sum(c*e((j*k % (p-1))/(p-1)) for k, c in residues.items())
              for j in range(0, p-1, 2)]
    assert abs(sum(values)/len(values)) < 1e-11
    assert isclose(sum(abs(x)**2 for x in values)/len(values),
                   sum(c*c for c in residues.values()), abs_tol=3e-12)
    return len(residues)


if __name__ == '__main__':
    assert __debug__
    transforms = cosets = frequencies = tests = 0
    for p in [n for n in range(3, 120) if prime(n)]+[1093]:
        ind = exponents(p)
        if p < 50:
            transforms += theta_check(p, ind)
            cosets += projected(p, ind)
        frequencies += parseval(p, ind)
        tests += 1
    assert frequencies > 0
    print("Theta transformations across both parities", transforms)
    print("Coset identities", cosets)
    print("Even-twist Parseval checks", tests)
    print("Distinct off-diagonal frequencies counted by prime", frequencies)
    print("All finite assertions passed.")
