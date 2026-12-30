"""Finite consistency tests for the base-3 draft. Run with Python 3.

Check entries, not just determinants. At all primes in the test range we
restore the known interior correction to the unmarked block. This permits
testing the pole calculation without assuming that the prime is Wieferich.
The limiting estimates are proved separately in the paper.
"""
from fractions import Fraction as Q
from functools import lru_cache
from math import isqrt


def mod(x, p):
    return x.numerator * pow(x.denominator, -1, p) % p


@lru_cache(None)
def g(u, j):
    def boundary(x):
        return sum((i+s*x)**(-j) for i in range(u % 3, u+1, 3)
                   for s in [-1, 1] if 0 < i+s*x < u)
    return boundary(Q(3, 4)) - boundary(Q(1, 2))


@lru_cache(None)
def entry(a, b):
    if a == b:
        return g(a, 2)
    return Q(2*a, b*b-a*a)*(g(a, 1)-g(b, 1))


def primes(lim):
    for p in range(5, lim+1):
        if all(p % k for k in range(2, isqrt(p)+1)):
            yield p


def indices(n):
    a, b = 9*n//5, 6*n//5
    rows = [u for u in range(1, a+1) if u%3 == 0 or (u <= b and u%3 == 1)]
    cols = [u for u in range(1, a+1) if u%3 == 0 or (u <= b and u%3 == 2)]
    assert len(rows) == len(cols) == n
    return rows, cols


def verify(p, n):
    R, C = indices(n)
    M = 9*n//5
    I = [k for k in range(1, p) if 2*k > p and 4*k < 3*p]
    S = [k for k in I if k % 3 == 0]
    B = [sum(pow(k, -1, p) for k in I if k % 3 == r) for r in range(3)]
    q = (pow(3, p-1, p*p)-1)//p
    assert (2*(2*B[0]-B[1]-B[2])-3*q) % p == 0

    def mark(u):
        return (u % 3 == 0 and 2*u > p) or (u % 3 == p % 3 and 4*u > p)

    def kept(u):
        if u % 3 == 0:
            return 4*u < 3*p
        if u % 3 == p % 3:
            return 2*u < p and not (p-u in S and p-u <= M)
        return True

    def vec(u, row):
        if mark(u):
            t0 = u if u % 3 == 0 else p-u
            v = (2 if row else -2) if u % 3 == 0 else 4
            assert t0 in S
            return [v*int(t == t0) for t in S]
        return [(pow(t+u, -1, p) + (-1 if row else 1)*pow(t-u, -1, p)) % p
                for t in S]

    def interior(u):
        return B[u % 3]+B[-u % 3]

    rows = {a: vec(a, True) for a in R if kept(a)}
    cols = {b: vec(b, False) for b in C if kept(b)}
    count = 0
    for a in R:
        for b in C:
            k = mark(a)+mark(b)
            if a+b == p or abs(a-b) == p:
                assert k >= 1 and not (kept(a) and kept(b))
                k = 2
            x = mod(p**k*entry(a, b), p)
            if kept(a) and kept(b):
                if not k and a != b:
                    x += mod(Q(2*a, b*b-a*a)*(interior(a)-interior(b)), p)
                assert (x-sum(y*z for y, z in zip(rows[a], cols[b]))) % p == 0
                count += 1
    return count


@lru_cache(None)
def scaled(p, a, b):
    return mod(p*p*entry(a, b), p**3)


def truncated_valuation(matrix, p):
    """Return sum min(3,v_p(d_i)) over the Smith factors d_i."""
    power, total = p**3, 0
    while matrix and power > 1:
        pivot = next(((i,j) for i,row in enumerate(matrix)
                      for j,x in enumerate(row) if x % p), None)
        if pivot is None:
            total += len(matrix)
            power //= p
            matrix = [[x//p for x in row] for row in matrix]
            continue
        i,j = pivot
        head = matrix.pop(i)
        unit = pow(head.pop(j), -1, power)
        for h,row in enumerate(matrix):
            multiple = row.pop(j)*unit % power
            if multiple:
                matrix[h] = [(x-multiple*y) % power for x,y in zip(row,head)]
    return total


def check_small(p, n):
    """Check the savings on the actual lists, before interval rounding."""
    a, b = 9*n//5, 6*n//5
    rows, cols = indices(n)
    assert 4*a < p*p and 2*p <= 3*n
    saving = 0
    count0 = count1 = loss = 0
    for t in range(1, (p+1)//2):
        s = p*t % 3
        if p > b:
            if s == 0:
                saving += 1 + (t < p-b)
            if s == 2:
                saving += 3 if t > a-p else int(t > p-b)
            continue
        seq = sorted([*range(t,a+1,p), *range(p-t,a+1,p)])
        i, j = len(seq), sum(u <= b for u in seq)
        diff = sum([0,-1,1][u*p % 3] for u in seq[:j])
        saving += max(diff, 0)
        if (s == 0 and i%6 != 0 and j%6 in (0, 1, 5)) or (
                s == 2 and i%6 != 3 and j%6 in (2, 3, 4)):
            saving += 1
        if b <= 2*p and p <= n and p > 29:
            count0 += int(s == 0 and t < min(b-p, 2*p-b))
            count1 += int(s == 1 and 4*t < p and t < min(2*p-b, a-2*p))
            loss += int(s == 2 and t < 2*p-a)
    saving += count1 + max(0, count0+count1-loss)
    actual = truncated_valuation([[scaled(p,u,v) for v in cols] for u in rows], p)
    assert actual >= saving, (p,n,actual,saving)


if __name__ == "__main__":
    upper = [(p,n) for p in primes(157) for n in range(10,101,10) if 3*n < 2*p]
    count = sum(verify(p,n) for p,n in upper)
    print(f"Passed {len(upper)} large-prime checks and {count} retained entries.")
    lower = [(p,n) for p in primes(151) for n in range(10,101,10)
             if 4*(9*n//5) < p*p and 2*p <= 3*n]
    for p,n in lower:
        check_small(p,n)
    print(f"Passed {len(lower)} small-prime checks modulo p^3.")
