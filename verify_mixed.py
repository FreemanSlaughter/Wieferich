"""Check the mixed determinant in Theorem 3 of product.tex directly.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from math import isqrt, prod
from random import Random


def rank_det(rows, p):
    a = [row[:] for row in rows]
    n = len(a)
    rank, det = 0, 1
    for j in range(n):
        k = next((i for i in range(rank, n) if a[i][j]), None)
        if k is None:
            continue
        if k != rank:
            a[rank], a[k] = a[k], a[rank]
            det = -det
        r = a[rank]
        det = det*r[j] % p
        inv = pow(r[j], -1, p)
        for i in range(rank+1, n):
            z = a[i]
            c = z[j]*inv % p
            if c:
                for h in range(j, n):
                    z[h] = (z[h]-c*r[h]) % p
        rank += 1
    return rank, (det % p if rank == n else 0)


def check(p, a, b, rng):
    evens = list(range(2, (p+2)//3, 2))
    odds = list(range(1, (p+1)//2, 2))
    T = list(range(2*(p//6+1), (p+1)//2, 2))
    s = len(T)
    OR, OC = rng.sample(odds, s+b), rng.sample(odds, s+a)
    ER, EC = rng.sample(evens, a), rng.sample(evens, b)
    X, Y = OR+ER, OC+EC

    # Compute the two boundary sums modulo p from their definitions.
    inv = [0]+[pow(i, -1, p) for i in range(1, p)]
    g1, diag = {}, {}
    for x in set(X+Y):
        u = v = 0
        for k in range(1, 2*x, 2):
            z = 2*inv[k]
            u += z
            v += z*z
        for k in range(1+x%2, 3*x, 2):
            if k % 3:
                assert k % p
                z = 3*inv[k % p]
                u -= z
                v -= z*z
        g1[x] = u % p
        diag[x] = v*inv[2*x % p] % p
    S = [[diag[x] if x == y else
          (g1[x]-g1[y])*inv[(y*y-x*x) % p] % p for y in Y] for x in X]
    rank, det = rank_det(S, p)
    q = (pow(2, p-1, p*p)-1)//p
    expected = pow(-1, a*b, p)*pow(2*q, a+b, p)*prod(-2*t for t in T)
    for I, J in [(OR, T+EC), (OC, T+ER)]:
        k, val = rank_det([[inv[(j*j-i*i) % p] for j in J] for i in I], p)
        assert k == len(I)
        expected *= val
    assert det == expected % p and rank == (s if q == 0 else s+a+b)
    return rank, det


if __name__ == '__main__':
    rng = Random(8089951)
    checks = 0
    for p in range(5, 140, 2):
        if any(p % k == 0 for k in range(2, isqrt(p)+1)):
            continue
        s = p//4-p//6
        m = min(p//6, (p+1)//4-s, 4)
        for a in range(m+1):
            for b in range(m+1):
                check(p, a, b, rng)
                checks += 1
    print("Passed", checks, "mixed determinant and rank comparisons.")
    for p in [1093, 3511]:
        rank, det = check(p, 3, 5, rng)
        print("p =", p, "rank =", rank, "determinant modulo p =", det)
