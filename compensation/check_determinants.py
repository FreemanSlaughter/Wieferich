"""Unmodified rational determinants for the three signed grids with s=1.

This is a separate finite illustration, with no artificial regular corrections.
Use only Python's standard library. Results have no asymptotic force.
"""
from fractions import Fraction as Q
from math import prod, lcm, log, isqrt
from check_large import GRIDS, WEIGHTS

def window(u, r):
    # The node is u/14 and the offset is r/14.
    e = 1 if u > 0 else -1
    start = (e*(u-r)-1) % 14+1
    return sum((Q(14, j) for j in range(start, abs(u), 14)), Q(0))

def matrix(m):
    # Conjugate by the change to monomials in 14t.
    a = [[Q(0)]*m for _ in range(m)]
    for i, w in zip(GRIDS, WEIGHTS):
        grid = [14*j+(7-i) % 14 for j in range(-m//2, m//2)]
        for u in grid:
            g = w*(window(u, 7)-window(u, 6))
            coeff = [1]
            for v in grid:
                if v != u:
                    coeff = [x-v*y for x, y in zip([0]+coeff, coeff+[0])]
            g /= prod(u-v for v in grid if v != u)
            for j in range(m):
                for k, c in enumerate(coeff):
                    a[k][j] += c*g
                g *= u
    return a

def determinant(a):
    m = len(a)
    denominators = [lcm(*(x.denominator for x in row)) for row in a]
    t = [[int(d*x) for x in row] for d, row in zip(denominators, a)]
    prev = 1
    for j in range(m-1):
        pivot = t[j][j]
        assert pivot
        for i in range(j+1, m):
            for k in range(j+1, m):
                num = pivot*t[i][k]-t[i][j]*t[j][k]
                t[i][k], rem = divmod(num, prev)
                assert rem == 0
        prev = pivot
    return Q(t[-1][-1], prod(denominators))

def report(m):
    d = determinant(matrix(m))
    assert d
    rest = d.denominator
    costs = [0., 0., 0.]
    for p in range(2, 7*m+1):
        if any(p % f == 0 for f in range(2, isqrt(p)+1)):
            continue
        while rest % p == 0:
            rest //= p
            costs[0 if p == 7 else 1 if p <= m else 2] += log(p)/m**2
    assert rest == 1
    print(m, *(f"{x:.6f}" for x in [log(abs(d.numerator))/m**2]+costs), flush=True)

if __name__ == '__main__':
    print("m    log numerator/m^2    denominator costs at 7, other p<=m, p>m")
    for size in (8, 12, 16, 20, 24, 28):
        report(size)
