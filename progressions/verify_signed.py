"""Independent checks of the linear matrices and density calculations."""
from fractions import Fraction as Q
from math import isqrt, prod
from verify_moving import determinant
from verify_single import CLASSES, check_prime, gain, window


def g(u, m, r, moved):
    def oriented(w, d):
        w *= 6
        lo, hi = sorted((w, 0))
        return (1 if w >= 0 else -1)*sum(
            (Q(12, j) for j in range(lo+(w-d-lo)%12, hi, 12)), Q(0))
    translation = m//2 if moved else 0
    return oriented(u-translation, 3*r % 12) - oriented(u+translation, 2*r % 12)


def v(x, p):
    assert x
    def count(d):
        n = 0
        while d % p == 0:
            n += 1
            d //= p
        return n
    return count(x.numerator)-count(x.denominator)


def primes(n):
    for p in range(3, n+1, 2):
        if all(p % j for j in range(3, isqrt(p)+1, 2)):
            yield p


def matrix_checks():
    total = checks = 0
    for m in (4, 8, 12, 16, 24):
        # For r=7 the unshifted pair is (b,c)=(3/4,1/6).
        for moved, classes in ((False, (1, 7)), (True, CLASSES)):
            for r in classes:
                vals = {u: g(u, m, r, moved) for u in range(-m, m)}
                K = [[(vals[u]-vals[w])/(u-w) for w in range(1-m,m,2)]
                     for u in range(-m,m,2)]
                # Partial fractions at the odd nodes contribute the cross
                # product. Divide by both within-grid Vandermondes.
                a, b = range(-m,m,2), range(1-m,m,2)
                cross = prod(u-w for u in a for w in b)
                vand = prod(v-u for u in a for v in a if u < v)
                delta = determinant(K)*Q(cross, vand**2)
                assert delta
                total += 1
                for p in primes(18*m):
                    if p <= m:
                        power = p
                        j = 0
                        while power <= 9*m:
                            power *= p
                            j += 1
                        assert v(delta,p) >= -m*j
                    else:
                        # Each distinct marked residue costs one.
                        singular = {u%p for u in vals if vals[u].denominator%p == 0}
                        assert v(delta,p) >= -len(singular), (m,r,moved,p,v(delta,p),singular,vals)
                    checks += 1
    print(total, "nonzero rational determinants,", checks, "valuation checks")


def pair_checks():
    total = 0
    for m in (8, 16, 24, 40):
        for r in (1, 5):
            q = Q(1 if r == 1 else 3, 4)
            for p in primes(12*m):
                if p <= m:
                    continue
                marked = []
                for u in range(-m, m):
                    a, x = window(6*u, 2, p)
                    b, y = window(6*u, int(12*q), p)
                    if a or b:
                        marked.append(u%p)
                        continue
                    if p % 12 not in (r, 12-r):
                        continue
                    sign = 1 if p%6 == 1 else -1
                    z = Q(u,2)%1
                    def H(w):
                        return sum(pow(i,-1,p) for i in range(1,int(p*(w%1))+1))
                    C = H(Q(1,4)-z)-H(Q(1,6)-z)
                    F = sum(2*pow(2*t+sign*u,-1,p) for t in range(p//6+1,p//4+1))
                    assert (y-x-F+C)%p == 0
                U = max(0, Q(m,2)-Q(p,6))
                V = max(0, Q(m,2)-Q(p,4))
                W = max(0, Q(m,2)-Q(p,3))
                if p%12 in (r,12-r):
                    assert len(set(marked)) <= U+V-min(V,Q(p,12))+3
                else:
                    assert len(marked) <= U+2*V+W+4
                total += 1
    print(total, "untranslated signed window checks")


def wieferich_cases():
    for p,m in ((1093,184),(3511,584)):
        r = p%12
        assert pow(2,p-1,p*p) == 1
        check_prime(m,p,r)
        # Near p=6m all entries are unmarked. Verify the rational-function
        # representation simultaneously at all 2m nodes. With zero or one
        # pole the exact rank of the divided-difference matrix is 0 or 1.
        L, H = sorted((Q(p,6)+m//4, Q(p,4)-m//4))
        poles = list(range(int(L)+1, int(H)+1))
        assert len(poles) <= 1
        vals = []
        for u in range(-m,m):
            b, x = window(6*u-3*m, 3*r%12, p)
            c, y = window(6*u+3*m, 2*r%12, p)
            assert not b and not c
            vals.append((x-y)%p)
        assert len(set(vals)) == (2*m if poles else 1)
        print(f"p={p}, m={m}, target={r}, moved matrix rank mod p={len(poles)}")


def density_checks():
    log2_upper = Q('0.693148')
    margin = Q(115,48)-Q(3,2)-log2_upper/2
    assert 6*(7*margin/6-Q(1,48))/55 > Q('0.06763')
    assert 24*margin/115 > Q('0.11462')
    # Endpoint limits for each two-scale overlap. Both pieces are affine.
    pair = lambda x: min(5*x/12, 1-x/12)
    moving = lambda x: 1-abs(x/12-Q(1,2))
    for profile, ratio, cap, knots in (
            (gain, 7, Q(1), (Q(1), Q(2), Q(18,7))),
            (pair, 7, Q(5,6), (Q(1), Q(12,7))),
            (moving, 5, Q(1), (Q(3), Q(18,5)))):
        assert all(profile(t)+profile(t*ratio) <= cap for t in knots)
    print("Geometric-scale overlap inequalities verified")


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    matrix_checks()
    pair_checks()
    wieferich_cases()
    density_checks()
