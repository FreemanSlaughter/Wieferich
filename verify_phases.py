"""Check constants and finite character identities in phases.tex.

Freeman Slaughter, University of South Florida, fslaughter@usf.edu
Rational interval arithmetic for the table. Fourier checks use finite
Gaussian sums and floating point. They do not test any limiting assertion.
"""
from collections import defaultdict
from fractions import Fraction as F
from math import erfc, gcd, hypot, isqrt, log, pi, sqrt

from verify_switch import divisors, prime
from verify_twists import e, exponents, q


def atan_interval(b, n=28):
    assert n % 2 == 0 and b > 1
    s = sum(F((-1)**j, (2*j+1)*b**(2*j+1)) for j in range(n))
    return s, s + F(1, (2*n+1)*b**(2*n+1))


def constants():
    l5, u5 = atan_interval(5)
    l239, u239 = atan_interval(239)
    pl, pu = 16*l5-4*u239, 16*u5-4*l239
    assert 3 < pl < pu < 4
    scale = 10**45
    for a, density, rounded, bound in [
            (2, "0.6632319065888", "0.740384", "2.982093"),
            (3, "0.9346509", "0.548569", "3.025441"),
            (5, "0.9712065", "0.348444", "2.676822")]:
        lo = hi = F(0)
        for j in range(25):
            k = 2*j+1
            v = isqrt(2*scale**2 // (1+a**(2*k)))
            lower, upper = F(v, k*scale), F(v+1, k*scale)
            if j == 24:  # First omitted positive term bounds the remainder.
                hi += upper
            elif j % 2:
                lo, hi = lo-upper, hi-lower
            else:
                lo, hi = lo+lower, hi+upper
        lo, hi = 4*lo/pu, 4*hi/pl
        tol = F(1, 2*10**6)
        assert F(rounded)-tol < lo < hi < F(rounded)+tol
        upper = 2*(1+F(density)*hi)
        assert F(bound)-2*tol < upper < F(bound)
        print(f"Base {a}   C rounds to {rounded}   "
              f"2(1+C U) < {bound} for U = {density}")


def exponents_check():
    for j in range(1, 11):
        k = F(j, 10)  # Worst endpoint of each monotone upper bound.
        assert -F(1, 2)+k/(2*j) == -F(9, 20)
        slope = 1-F(1, 2*j)-F(1, 2*j+2)
        assert slope > 0
        assert -F(1, j+1)-slope*k == -F(2*j*j+19, 20*(j+1)) <= -F(9, 20)
    print("Exponent inequalities verified for j = 1 through 10")


def local_checks():
    # Exact Parseval integral from the partial fractions in Theorem 6.
    def c(A):
        if not A:
            return F(1)
        d = {l: F(l-1, l) for l in A}
        for l in A:
            for r in A:
                if r != l:
                    d[l] *= F(r-1, r-l)
        return sum(v*w*F(l*r, l*r-1)
                   for l, v in d.items() for r, w in d.items())

    S = (2, 3, 5)
    multipliers = [c(S[:i]) for i in range(4)]
    assert multipliers == [1, F(1, 3), F(7, 30), F(584, 2835)]
    losses = {a: multipliers[i]-multipliers[i+1] for i, a in enumerate(S)}
    for mask in range(8):
        A = [a for j, a in enumerate(S) if mask >> j & 1]
        assert c(A) <= 1-sum(losses[a] for a in A)
    print("Local factors", " ".join(map(str, multipliers)))
    for label, bounds, rounded in [
        ("Natural", ["0.6632319065888", "0.9346509", "0.9712065"], "0.768166"),
        ("Weighted", ["0.5254172012486", "0.89682462", "0.9509125"], "0.671953")
    ]:
        upper = 1-sum(losses[a]*(1-F(b)) for a, b in zip(S, bounds))
        assert F(rounded)-F(1, 10**6) < upper < F(rounded)
        print(label, "mean multiplier <", rounded)

    # Permutations of the three local factors at sigma = 1.
    from itertools import product
    checks = 0
    for p in (5, 7, 11, 17, 23):
        factors = [[(a-1)**2/abs(a-e(h/p))**2 for h in range(p)] for a in S]
        aligned = sum(x*y*z for x, y, z in zip(*factors))
        # A change of variable fixes the first nonzero multiplier at one.
        for j, k in product(range(1, p), repeat=2):
            v = sum(factors[0][h]*factors[1][h*j % p]*factors[2][h*k % p]
                    for h in range(p))
            assert v <= aligned+1e-11
            checks += 1
    print("Local rearrangement checks", checks)


def weight(p, u, v):
    r = hypot(u, v)
    return sqrt(2)/(log(p)*r)*sum(
        erfc(sqrt(pi)*n*r/p)/n for n in range(1, 2+int(6*p/r)) if n % p)


def finite_checks(p):
    # Complete the h-sum, retain height below p and truncate the erfc sum.
    # The even-character transform indexes residues modulo sign.
    ind, N = exponents(p), (p-1)//2
    roots = [e(k/N) for k in range(N)]
    groups = defaultdict(list)
    for n in range(1, p):
        groups[q(n, p)].append(n)
    bins = [0.0]*N
    lifts = set()
    for group in groups.values():
        for u in group:
            for v in group:
                if gcd(u, v) != 1:
                    continue
                residue = u*pow(v, -1, p) % p
                assert residue not in lifts
                lifts.add(residue)
                bins[(ind[u]-ind[v]) % N] += weight(p, u, v)
    values = [sum(w*roots[j*k % N] for k, w in enumerate(bins))
              for j in range(N)]
    assert max(abs(v.imag) for v in values) < 1e-11
    for k in range(N):
        coeff = sum(v*roots[-j*k % N] for j, v in enumerate(values))/N
        assert abs(coeff-bins[k]) < 1e-11
    arcs = 0
    for a in (2, 3, 5):
        if a >= p:
            continue
        # Use integers at the endpoints of the open half-circle.
        selected = [j for j in range(1, N)
                    if 4*min(j*ind[a] % N, -j*ind[a] % N) < N]
        if not selected:
            continue
        arcs += 1
        direct = sum(values[j] for j in selected)
        spectral = sum(w*sum(roots[j*k % N] for j in selected)
                       for k, w in enumerate(bins))
        assert abs(direct-spectral) < 1e-10
        if q(a, p) == 0:
            assert bins[ind[a] % N] >= weight(p, a, 1)
    multipliers = 0
    for m in divisors(N):
        units = [h for h in range(1, m+1) if gcd(h, m) == 1]
        total = 0j
        tau = len(divisors(m))
        for j in range(1, 2*m+1):
            term = sum(roots[((h*j) % m)*(N//m)] for h in units)
            assert abs(term) <= gcd(j, m)+1e-10
            total += term
            assert abs(total) <= j*tau+1e-9
            multipliers += 1
    return N, arcs, multipliers


if __name__ == "__main__":
    assert __debug__
    constants()
    exponents_check()
    local_checks()
    primes = [p for p in range(5, 150) if prime(p)]+[1093]
    totals = list(map(sum, zip(*(finite_checks(p) for p in primes))))
    print("Primes tested", len(primes))
    print("Fourier coefficients", totals[0])
    print("Nonempty half-circle selections", totals[1])
    print("Generator multiplier checks", totals[2])
    print("All finite assertions passed.")
