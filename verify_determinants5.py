"""Direct rational determinants and integer-count versions of the local bounds.

Use Python 3.9 or later without -O. This checks finite examples, not the limits.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from math import isqrt, lcm, prod


@lru_cache(None)
def window(u, j):
    t = F(u, 10)
    return sum(sign * (t + k + F(e, d)) ** (-j)
               for sign, d in [(1, 5), (-1, 6)]
               for e in [-1, 1] for k in range(-int(t) - 2, 1)
               if 0 < t + k + F(e, d) < t)


def kappa(u):
    return 0 if u % 5 == 0 else 2 if u % 10 in (1, 9) else 13


def determinant(a):
    """Absolute value of the determinant by fraction-free elimination."""
    denom = 1
    for i, row in enumerate(a):
        d = lcm(*(x.denominator for x in row))
        a[i] = [int(x * d) for x in row]
        denom *= d
    n = len(a)
    previous = 1
    for i in range(n-1):
        j = next(j for j in range(i, n) if a[j][i])
        a[i], a[j] = a[j], a[i]
        pivot = a[i][i]
        for r in range(i+1, n):
            for c in range(i+1, n):
                num = pivot * a[r][c] - a[r][i] * a[i][c]
                a[r][c], rem = divmod(num, previous)
                assert not rem
        previous = pivot
    assert a[-1][-1]
    return F(abs(a[-1][-1]), denom)


def delta(m):
    a, groups = [], defaultdict(list)
    for u in range(1, 5*m, 2):
        y, c, g = u*u, kappa(u), window(u, 1)
        z = [y**i for i in range(m)]
        a.append(z + [c*x for x in z] + [g*x for x in z])
        groups[c].append(y)
        if c == 0:
            dz = [0] + [i*z[i-1] for i in range(1, m)]
            gp = -window(u, 2)/(20*u)
            a.append(dz + [0]*m + [g*d+gp*x for d, x in zip(dz, z)])
            groups[c].append(y)
    assert len(a) == 3*m and all(len(v) == m for v in groups.values())
    V = prod(abs(x-y) for v in groups.values() for x, y in combinations(v, 2) if x != y)
    return determinant(a) / V


def order(n, p):
    assert n > 0
    count = 0
    while n % p == 0:
        count += 1
        n //= p
    return count


def local_bound(m, p):
    split = p % 5 in (1, 4)
    if 2*p >= 5*m:
        # Section 5. Recover all the within-group factors and use the
        # additional cross-group pairs in the split case.
        total = 0
        for u in range(1, 5*m, 2):
            s = u * pow(p, -1, 10) % 10
            if s == 9 and 3*u > 2*p:
                total -= 1
            if split:
                if s == 3 and 3*u > 4*p:
                    total -= 1
            else:
                if s == 3 and 3*u > 4*p:
                    total -= 1
                if s in (5, 7) and u > p:
                    total -= 2 if s == 5 else 1
        return total

    # Section 4. Include a conservative allowance for the zero square.
    assert p*p > 30*m
    improvement = split and 4*p >= 5*m
    val = 0 if improvement else -m
    for t in range(1, p, 2):
        K = sum(abs(t + 2*j*p) < 5*m for j in range(-(5*m//p)-1, 5*m//p+2))
        s = t * pow(p, -1, 10) % 10
        if improvement:
            row = {2: [0,1,0,0,1], 3: [1,1,0,1,1+(3*t > 2*p)], 4: [2,2,1,1,2]}
            val -= row[K][s//2]
        elif ((K % 10 in (2, 8) and s == 7 and not split) or
              (K % 10 in (3, 7) and s == 9 and 3*t > 2*p)):
            val -= 1
    zero = Counter(kappa(u) for u in range(p, 5*m, 2*p))
    zero[0] *= 2
    val -= sum(zero.values())**2 + 2*zero[0]
    return val


if __name__ == '__main__':
    for k in range(-60, 61):
        x = 1+10*k
        d = F(10,x+2)+F(10,x+8)-F(30,3*x+5)-F(30,3*x+25)
        assert window(abs(x+10),1) - window(abs(x),1) == d
    for m in [4, 6, 8, 12, 16, 20, 24]:
        value = delta(m)
        def v(p):
            return order(value.numerator, p) - order(value.denominator, p)
        count = 0
        for p in range(isqrt(30*m)+1, 30*m+1):
            if any(p % j == 0 for j in range(2, isqrt(p)+1)):
                continue
            low = local_bound(m, p)
            assert v(p) >= low, (m,p,v(p),low)
            count += 1
        print('m',m,'matrix order',3*m,'v5',v(5),'local checks',count)
