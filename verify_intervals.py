"""Check the finite Fourier and interval arguments in Section 5 of orders.tex.

Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from collections import Counter
from fractions import Fraction
from math import erfc, exp, gcd, log, pi, sqrt
from verify_twists import EULER, e, exponents
from verify_switch import divisors


def check_roots():
    tests = 0
    for m in range(2, 67):
        units = [a for a in range(m) if gcd(m, a) == 1]
        phi = len(units)
        for j in range(1, 2*m+1):
            c = sum(e((a*j % m)/m) for a in units)
            assert abs(c) <= gcd(j, m)+1e-10
            tests += 1
        for n in range(m, 151, m):
            freq = Counter(a % m for a in range(n) if gcd(a, n) == 1)
            assert set(freq) == set(units) and len(set(freq.values())) == 1
            tests += 1
        for j in [1, 2, 4, 9, m, m+1, 2*m+7]:
            for sample in [units, list(range(m))]:
                value = sum(sum(e((a*i % m)/m) for i in range(j))
                            for a in sample)/(j*len(sample))
                assert abs(value-1/j) <= len(divisors(m))/phi+1e-10
                tests += 1
    return tests


def check_intervals():
    padded = multipliers = 0
    for j0 in range(1, 13):
        for h in range(1, j0+1):
            for j in range(j0, 2*j0+4):
                for sign in (-1, 1):
                    a, b = -sign*(h-1), j+sign*(h-1)
                    length = max(0, b-a)
                    weights = Counter(t+x-y for t in range(a, b)
                                      for x in range(h) for y in range(h))
                    for i in range(-2*h, j+2*h):
                        target = h*h*int(0 <= i < j)
                        assert sign*(weights[i]-target) >= 0
                    assert sum(weights.values()) == length*h*h
                    assert abs(length-j) <= 2*(h-1)
                    padded += 1
                    for t in [0, Fraction(1, 97), Fraction(1, 17),
                              Fraction(3, 13), Fraction(7, 15), Fraction(1, 2)]:
                        z = e(float(t))
                        envelope = (min(1, 1/(j0*t))*min(1, 1/(h*t)**2)
                                    if t else 1)
                        smoothed = sum(w*z**i for i, w in weights.items())/(j*h*h)
                        rectangle = sum(z**i for i in range(a, b))/j
                        triangle = abs(sum(z**i for i in range(h))/h)**2
                        assert abs(smoothed-rectangle*triangle) < 1e-11
                        assert abs(smoothed) <= 3*float(envelope)+1e-11
                        multipliers += 1
    return padded, multipliers


def check_converse():
    tests = 0
    for n in range(2, 22):
        vals = [Fraction(((i+3)**2 % n)+1, 3) for i in range(n)]
        for step in range(n):
            for j0 in (1, 2, n-1, n, n+2, 3*n+4):
                long = sum(vals[(step*i) % n]-1 for i in range(j0+1))
                short = sum(vals[(step*i) % n]-1 for i in range(1, j0+1))
                assert long-short == vals[0]-1
                assert abs(vals[0]-1) <= (2*j0+1)*max(abs(long)/(j0+1), abs(short)/j0)
                tests += 1
    return tests


def check_constant():
    diagonals = transforms = 0
    for p in (5, 7, 11, 17, 23, 31, 37, 43, 61, 97, 1093, 3511, 10007):
        main = 2*log(p)+EULER-log(8*pi)
        diagonal = 2*sum(erfc(sqrt(2*pi)*n/p)/n for n in range(1, 5*p) if n % p)
        assert abs(p*(diagonal-main)) < 3
        diagonals += 1
        if p > 100:
            continue
        ind = exponents(p)
        for a in range(2, p-1, 2):
            def theta(y):
                return sum(e((ind[n % p]*a % (p-1))/(p-1))*exp(-(n*y)**2)
                           for n in range(1, 1+int(10/y)) if n % p)
            for t in (0.32, 0.8, 1.3, 3.7):
                y = t*sqrt(pi/p)
                assert abs(abs(theta(y))-abs(theta(pi/(p*y)))/t) < 1e-11
                transforms += 1
    return diagonals, transforms


if __name__ == '__main__':
    assert __debug__
    print("Root distributions, Ramanujan bounds and signed means", check_roots())
    padded, multipliers = check_intervals()
    print("Inner and outer intervals with exact weights", padded)
    print("Smoothed Fourier multipliers and envelopes", multipliers)
    print("Converse by subtraction with rational weights", check_converse())
    diagonals, transforms = check_constant()
    print("Diagonal constant checks", diagonals)
    print("Nonprincipal even theta transformations modulo p", transforms)
    print("All finite assertions passed.")
