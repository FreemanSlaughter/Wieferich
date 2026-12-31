"""Exact tests for the fixed-base, prescribed-progression reduction."""
from fractions import Fraction as Q
from math import gcd, lcm, prod, isqrt


def factors(a):
    n = abs(a)
    assert n > 1
    result = {}
    q = 2
    while q*q <= n:
        while n % q == 0:
            result[q] = result.get(q,0)+1
            n //= q
        q += 1
    if n > 1:
        result[n] = 1
    return result


def system(a, d, s):
    f = factors(a)
    D = lcm(d, 2*prod(f))
    assert gcd(s, D) == 1
    w = [Q(0)]*D
    for ell, e in f.items():
        w[D//2] += e
        for k in range(ell):
            w[(1+2*k)*D//(2*ell)] -= Q(e,ell)
    gamma = [Q(0)]
    for wi in w:
        gamma.append(gamma[-1]-wi)
    assert not gamma.pop()
    assert gamma[0] == gamma[1] == sum(gamma) == 0
    b, c = D//2, (D//2-s) % D
    weights = {(b-s*i) % D: g for i,g in enumerate(gamma) if g}
    assert b not in weights and c not in weights
    return D, b, c, weights


def mod(x, p):
    return x.numerator*pow(x.denominator,-1,p) % p


def window(u, b, D, p):
    low, high = sorted((0,u))
    start = low + (u-b-low) % D
    assert start > low
    return (1 if u >= 0 else -1)*sum(D*pow(j,-1,p) for j in range(start,high,D))


def reduce(rows, m, p):
    n = 0
    for j in range(m):
        pivot = next((k for k in range(n,len(rows)) if rows[k][j]),None)
        if pivot is None:
            continue
        rows[n], rows[pivot] = rows[pivot], rows[n]
        inv = pow(rows[n][j], -1, p)
        rows[n] = [x*inv % p for x in rows[n]]
        for k,row in enumerate(rows):
            if k != n and row[j]:
                rows[k] = [(x-row[j]*y) % p for x,y in zip(row,rows[n])]
        n += 1
    return n


def check(a,d,m,p):
    D,b,c,weights = system(a,d,p)
    assert 2*D*m < p < 4*D*m
    assert not m%2
    shift = 3*m*D//2
    lo, hi = sorted((Q(p*(D//2-1)+shift,D), Q(p*D//2-shift,D)))
    S = list(range(int(lo)+1,int(hi)+1))
    sign = 1 if p > 3*D*m else -1
    B = [[0]*m for _ in range(m)]
    q = (pow(a,p-1,p*p)-1)//p
    constant = 0
    for z,w in weights.items():
        grid = [j*D+z for j in range(-m//2,m//2)]
        rows = []
        def H(y):
            index = ((y-z)*pow(p,-1,D))%D
            return sum(pow(k,-1,p) for k in range(1,p*index//D+1))
        C = H(b)-H(c)
        constant += mod(w,p)*C
        for u in grid:
            g = window(u-shift,b,D,p)-window(u+shift,c,D,p)
            F = sign*sum(D*pow(D*v+u,-1,p) for v in S)
            assert (g-F+C)%p == 0
            val = [pow(u,j,p) for j in range(m)]
            rows.append(val+[g*y%p for y in val])
        assert reduce(rows,m,p) == m
        for i, row in enumerate(rows):
            for j,v in enumerate(row[m:]):
                B[i][j] = (B[i][j]+mod(w,p)*v)%p
    assert constant % p == q
    shifted = [row[:] for row in B]
    for j in range(m):
        shifted[j][j] = (shifted[j][j]+q)%p
    assert reduce(shifted,m,p) <= len(S)
    rank = reduce(B,m,p)
    if 2*len(S)<m:
        assert (2*rank < m) == (q==0)
    return rank,len(S),q


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    total = 0
    for a,d in ((2,8),(3,5),(5,7),(6,4),(7,9),(10,3),(11,2),(-15,8),(30,12)):
        D = system(a,d,1)[0]
        m = 4
        seen = set()
        for p in range(2*D*m+1,4*D*m,2):
            if any(p%j==0 for j in range(3,isqrt(p)+1,2)):
                continue
            if p%d in seen:
                continue
            seen.add(p%d)
            check(a,d,m,p)
            total += 1
    print(total, "prescribed-progression matrix tests with nine base/modulus pairs")
    for a,d,m,p in ((2,20,18,1093),(2,40,30,3511),(20,4,4,281)):
        rank,poles,q = check(a,d,m,p)
        assert not q
        print(f"a={a}, progression {p%d} mod {d}, p={p}, m={m}, rank={rank}, poles={poles}")


if __name__ == '__main__':
    main()
