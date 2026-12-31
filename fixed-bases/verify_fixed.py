"""Exact checks for the two harmonic constructions and rational matrix.
Run with python3 verify_fixed.py. No external packages are required.
"""
from collections import defaultdict
from fractions import Fraction as Q
from math import prod
from verify_sixth import primes, solve_squarefree


def factors(a):
    x = abs(a)
    assert x > 1
    out = {}
    d = 2
    while d * d <= x:
        while x % d == 0:
            out[d] = out.get(d, 0) + 1
            x //= d
        d += 1
    if x > 1:
        out[x] = 1
    return out


def laplacian(a):
    fac = factors(a)
    D = 4 * prod(fac)
    w = [Q(0)] * D
    for ell, e in fac.items():
        for h, c in ((1, 2), (3, 2), (2, -1)):
            w[h*D//4] += Q(c*e, 3)
            for j in range(ell):
                w[(h+4*j)*D//(4*ell)] -= Q(c*e, 3*ell)
    lam = [Q(0), Q(0)]
    for i in range(1, D-1):
        lam.append(w[i] + 2*lam[-1] - lam[-2])
    assert sum(lam) == lam[-1] == 0
    weights = defaultdict(Q)
    for i, v in enumerate(lam):
        assert lam[i-1] - 2*v + lam[(i+1) % D] == w[i]
        assert lam[-i] == v
        weights[abs(D//2-i)] += v
    shifts = {z:c for z, c in weights.items() if c}
    assert max(shifts) < D//2 - 1
    return D, shifts, {D//2-1: 1, D//2+1: 1, D//2: -2}


def sixth(a):
    f = factors(a)
    b, c = f.pop(2, 0), f.pop(3, 0)
    n = prod(f) if f else 5
    correction = {1: -Q(b,2)-Q(2*c,3), 2: Q(b,2), 3: Q(2*c,3)}
    weights = solve_squarefree(n, f, correction)
    shifts = {3*n - 6*j:v for j, v in enumerate(weights)}
    shifts[0] = Q(b,8) + Q(2*c,9)
    shifts[3*n] -= Q(b,8)
    shifts[2*n] = -Q(2*c,9)
    assert sum(shifts.values()) == 0
    return 6*n, {z:v for z, v in shifts.items() if v}, {
        6: 1, 6*n-6: 1, n: -1, 5*n: -1}


def mod(x, p):
    return x.numerator * pow(x.denominator, -1, p) % p


def quotient(a, p):
    return (pow(a, p-1, p*p)-1)//p


def check_harmonics():
    cases = [2, -3, 5, 6, 7, 10, 11, 20, 21, 35, 42, 70, -104,
             2**8*3**9, 2**3*3**2*5**2*7, 77, 143, 385]
    tables = {}
    for p in primes(1600):
        if p < 5:
            continue
        h = [0]
        for i in range(1, p):
            h.append((h[-1]+pow(i, -1, p)) % p)
        tables[p] = h
    for make in (laplacian, sixth):
        count = 0
        for a in cases:
            D, weights, d = make(a)
            for p, H in tables.items():
                if D % p == 0 or any(v.denominator % p == 0 for v in weights.values()):
                    continue
                b = pow(p, -1, D)
                total = sum(mod(v, p)*sum(c*H[((z+r)*b % D)*p//D]
                            for r, c in d.items()) for z, v in weights.items())
                assert total % p == quotient(a, p), (make.__name__, a, p)
                count += 1
        print(make.__name__, count, "direct harmonic checks")


def reduce_matrix(rows, p, width):
    """Row-reduce over F_p up to width, or over Q when p is zero."""
    a = [row[:] for row in rows]
    n = 0
    for i in range(width):
        k = next((j for j in range(n, len(a)) if a[j][i]), None)
        if k is None:
            continue
        a[n], a[k] = a[k], a[n]
        if p:
            inv = pow(a[n][i], -1, p)
            a[n] = [x*inv % p for x in a[n]]
        else:
            inv = Q(1) / a[n][i]
            a[n] = [x*inv for x in a[n]]
        for j in range(len(a)):
            if j == n or not a[j][i]:
                continue
            row = [x-a[j][i]*y for x,y in zip(a[j],a[n])]
            a[j] = [x % p for x in row] if p else row
        n += 1
    return n, a


def matrix(a, m, make=laplacian):
    D, weights, offsets = make(a)
    B = [[Q(0) for _ in range(m)] for _ in range(m)]
    for z, v in weights.items():
        rows = []
        for u in range(1, D*m//2+1):
            if u % D not in (z, -z % D):
                continue
            t = Q(u, D)
            g1 = g2 = Q(0)
            for r, c in offsets.items():
                for h in range((u+r-1) % D+1, u, D):
                    g1 += c*Q(D,h)
                    g2 += c*Q(D,h)**2
            vals = [t**(2*i) for i in range(m)]
            rows.append(vals + [g1*x for x in vals])
            if 2*z in (0,D):
                der = [Q(0)] + [i*vals[i-1] for i in range(1,m)]
                rows.append(der + [g1*x-g2*y/(2*t) for x,y in zip(der,vals)])
        rank, block = reduce_matrix(rows, 0, m)
        assert len(rows) == rank == m
        for i in range(m):
            for j in range(m):
                B[i][j] += v*block[i][m+j]
    return B


def check_matrices():
    plist = list(primes(3000))
    count = 0
    for a, m in [(2,6), (3,8), (5,8), (6,6), (7,10), (11,6),
                 (20,10), (20,12), (-104,4), (35,4)]:
        D, _, _ = laplacian(a)
        B = matrix(a, m)
        rank, _ = reduce_matrix(B, 0, m)
        assert rank == m
        for p in plist:
            if not D*m//2 < p < D*m:
                continue
            A = [[mod(x,p) for x in row] for row in B]
            if p % D not in (1, D-1):
                continue
            q = quotient(a, p)
            for j in range(m):
                A[j][j] = (A[j][j]+q) % p
            poles = [i for i in range(1,p//2+1) if 2*D*i > (D-2)*p]
            r, _ = reduce_matrix(A,p,m)
            assert r <= len(poles)
            coeff = [1]
            for t in poles:
                coeff = [(x-t*t*y) % p for x,y in zip([0]+coeff,coeff+[0])]
            for k in range(m-len(poles)):
                assert all(sum(x*y for x,y in zip(row[k:], coeff)) % p == 0 for row in A)
            if not q:
                print(f"Wieferich case a={a}, p={p}, m={m}, Q rank={rank}, "
                      f"modular rank={r}, pole count={len(poles)}")
            count += 1
    print(count, "matrix reductions including all prescribed kernel vectors")


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check_harmonics()
    check_matrices()
