"""Integer checks for Proposition on the sixth-shift gain in sixth.tex."""
from fractions import Fraction as Q
from itertools import combinations
from verify_fixed import matrix, primes, quotient, sixth


def valuation(x, p):
    assert x

    def v(y):
        k = 0
        while y % p == 0:
            y //= p
            k += 1
        return k

    return v(x.numerator) - v(x.denominator)


def determinant(B):
    rows = [r[:] for r in B]
    value = Q(1)
    for i in range(len(B)):
        j = next(k for k in range(i, len(B)) if rows[k][i])
        if i != j:
            rows[i], rows[j] = rows[j], rows[i]
            value = -value
        pivot = rows[i][i]
        value *= pivot
        for r in rows[i+1:]:
            c = r[i]/pivot
            for t in range(i+1, len(B)):
                r[t] -= c*rows[i][t]
    return value


def counts(D, shifts, offsets, p, m):
    n = D//6
    assert p % n in (6 % n, -6 % n) and 3*n*m < 4*p < 24*n*m
    k = (n+3)//6
    lo, hi = sorted((Q(1,6), Q(k,n)))
    S = [v for v in range(1, p//2+1) if lo*p < v < hi*p]
    poles = {(v*D)**2 % p for v in S}
    assert abs(len(S)-Q(p,D)) < 1
    pairs = marks = extra = 0
    for z in shifts:
        nodes = [u for u in range(1, D*m//2+1) if u % D in (z, -z % D)]
        for v, u in combinations(nodes, 2):
            if (u*u-v*v) % p == 0:
                assert v + u == 6*p and (u*u-v*v) % (p*p)
                pairs += 1
        for u in nodes:
            h = [j for j in range(p,u,p) if (j-u) % D in offsets]
            pole = u*u % p in poles
            assert not pole or h
            if h:
                assert 2*z not in (0,D)
                assert min(h) in (2*p, 3*p)
                marks += 1
                if not pole:
                    assert u > 3*p
                    extra += 1
    L = max(0, Q(m,2)-Q(p,3*n))
    J = max(0, Q(m,2)-Q(p,2*n))
    assert pairs <= J+1 and extra <= J+1 and marks <= L+J+2
    return m-len(S)-marks-pairs-extra, marks, pairs


def main():
    total = 0
    for n in (5,7,11,13,17,19,35):
        D = 6*n
        shifts = {0, 2*n, *range(3, 3*n+1, 6)}
        offsets = {6, D-6, n, D-n}
        for p in primes(900):
            if p % n not in (6 % n, -6 % n):
                continue
            for m in (4,8,12,18,24):
                if 3*n*m < 4*p < 24*n*m:
                    counts(D, shifts, offsets, p, m)
                    total += 1
    print(total, "full-grid checks of poles, marks and pairs")
    # Selected prime and exponent combinations give q_p(n*2**b)=0.
    tests = [(5,19,15,4), (5,31,14,8), (5,41,19,10), (5,59,22,14),
             (7,29,1,4), (7,41,18,6), (7,43,32,8),
             (11,61,22,6), (13,71,1,6)]
    for n, p, b, m in tests:
        a = n*2**b
        assert quotient(a,p) == 0
        D, shifts, offsets = sixth(a)
        assert all(v.denominator % p for v in shifts.values())
        low, marks, pairs = counts(D, shifts, offsets, p, m)
        actual = valuation(determinant(matrix(a,m,sixth)), p)
        assert actual >= low
        print(f"a={a}, p={p}, m={m}, marks={marks}, pairs={pairs}, "
              f"valuation={actual}, lower bound={low}")
    knots = [Q(3,4), Q(1), Q(3,2), Q(6)]
    def gain(y):
        return 1-y/6-max(0, Q(1,2)-y/3)-3*max(0,Q(1,2)-y/2)
    area = sum((b-a)*(gain(a)+gain(b))/2 for a,b in zip(knots,knots[1:]))
    assert area == Q(69,32)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
