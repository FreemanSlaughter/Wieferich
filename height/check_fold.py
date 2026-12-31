"""Exact checks for the folded signed grids. Standard library only.

Run with assertions enabled: python3 check_fold.py
"""
from fractions import Fraction as F
from functools import lru_cache
from math import gcd, isqrt, lcm, prod

H = F(1, 2)
A = F(1, 6)
B = F(5, 6)
C = F(1, 4)
J = F(3, 4)
CENTER = F(7, 12)
RIGHT = F(19, 12)


def positive(x):
    return max(F(0), x)


def cost(y):
    return min(F(1), positive(B-2*y) + positive(A-2*y)
               + positive(C-y) + positive(J-y))


def marks(y):
    return (positive(B-2*y) + positive(B-4*y)
            + positive(C-y) + positive(J-3*y))


def gain(y):
    # The value at 1/6 is the right-hand limit for integration.
    if y < A or y > RIGHT:
        return F(0)
    return 1 - abs(y-CENTER) + cost(y) - marks(y)


def sign_cost(y, q):
    assert q in (-1, 1)
    return positive(B-2*y) + (positive(J-y)-positive(1-4*y) if q == -1 else 0)


def check_areas():
    # Breakpoints of all positive parts and the absolute value.
    grid = sorted({F(0), A/2, B/2, C, J, A, B/4, J/3, CENTER, F(9, 44), RIGHT})
    # The decreasing sum in cost first falls to 1 at 5/24.
    assert B/4 == F(5, 24)
    assert positive(B-2*B/4) + positive(A-2*B/4) + (C-B/4) + (J-B/4) == 1

    def area(function, low):
        return sum((v-u)*(function(u)+function(v))/2
                   for u, v in zip(grid, grid[1:]) if u >= low)
    assert area(cost, F(0)) == F(115, 288)
    assert area(gain, A) == F(283, 288)
    assert area(marks, A) == F(23, 288)
    assert area(cost, A) - area(marks, A) == F(11, 72)
    assert gain(F(9, 44)) == cost(F(9, 44))
    assert area(lambda y: positive(gain(y)-cost(y)), A) == F(2401, 3168)
    area_pos = area(lambda x: sign_cost(x, 1), A)
    area_neg = area(lambda x: sign_cost(x, -1), A)
    assert (area_pos, area_neg) == (F(18, 288), F(63, 288))
    assert 2*area(cost, A)-area_pos-area_neg == F(53, 288)
    assert F(115, 288) - (F(53, 288)+F(2401, 3168))/4 > F(16, 100)
    print("Two-sign saving = 53/288. Positive valuation area = 2401/3168.")
    assert all(gain(x) >= 0 for x in grid)
    assert max(map(gain, grid)) == F(7, 6)
    print("Integral W = 115/288. Integral P = 283/288. Supremum P = 7/6.")


def factors(n):
    n = abs(n)
    out = {}
    for p in range(2, isqrt(n)+1):
        while n % p == 0:
            n //= p
            out[p] = out.get(p, 0)+1
    if n > 1:
        out[n] = 1
    return out


def system(a, d, s):
    fac = factors(a)
    D = lcm(d, 2*prod(fac))
    if D == 4:
        D = 8
    assert gcd(D, s) == 1
    w = [F(0)]*D
    for ell, e in fac.items():
        if ell == 2 and D % 8 == 4:
            # Average the distribution identity at x=1/l and x=-1/l.
            l = min(p for p in factors(D) if p != 2)
            for sign in (1, -1):
                w[sign*(D//l) % D] += F(e, 2)
                for j in (0, 1):
                    w[(sign+j*l)*(D//(2*l)) % D] -= F(e, 4)
        else:
            w[D//2] += e
            for j in range(ell):
                w[(1+2*j)*(D//(2*ell))] -= F(e, ell)
    assert not sum(w) and not w[0]
    assert all(v == w[-i] for i, v in enumerate(w))
    assert len({i % 2 for i, v in enumerate(w) if v}) == 1
    gamma = [F(0)]
    for v in w[:-1]:
        gamma.append(gamma[-1]-v)
    assert all(v == -gamma[(1-i) % D] for i, v in enumerate(gamma))
    assert not sum(gamma) and not gamma[0] and not gamma[1]
    weights = {i: 2*v for i, v in enumerate(gamma) if i % 2 == 0 and v}
    assert weights and sum(weights.values()) == 0
    b = D//2
    c = s*(b-1) % D
    grids = [((b-s*i) % D, v) for i, v in weights.items()]
    assert all(z not in (b, c) and (z-b) % 2 == 0 for z, _ in grids)
    return D, b, c, grids


def mod(v, p):
    return (v.numerator * pow(v.denominator, -1, p)) % p


def rank(rows, p):
    rows = [r[:] for r in rows]
    r = 0
    for i in range(len(rows[0])):
        pivot = next((j for j in range(r, len(rows)) if rows[j][i] % p), None)
        if pivot is None:
            continue
        rows[pivot], rows[r] = rows[r], rows[pivot]
        inv = pow(rows[r][i], -1, p)
        for j in range(r+1, len(rows)):
            scale = rows[j][i]*inv % p
            if scale:
                rows[j] = [(a-scale*b) % p for a, b in zip(rows[j], rows[r])]
        r += 1
    return r


def cardinal(points, x, p):
    """Monomial coefficients of the Lagrange cardinal polynomial at x."""
    den = 1
    coeff = [1]
    for v in points:
        if v != x:
            den = den*(x-v) % p
            coeff = [(a-v*b) % p for a, b in zip([0]+coeff, coeff+[0])]
    inv = pow(den, -1, p)
    return [(c*inv) % p for c in coeff]


def matrix_checks(grids, m, p, marked_count, distinct, qp, target, poles, nonpoles):
    # With marks, compute p B mod p. Without marks, compute B mod p.
    # At target Wieferich primes also check the larger row-scaled system.
    check_kernel = target and qp == 0
    mat = [[0]*m for _ in range(m)]
    side = [[0]*(m+marked_count) for _ in range(m)]
    extra = []
    for weight, data in grids:
        points = [x for x, _, _, _ in data]
        assert len(set(points)) == m
        for x, marked, scaled, regular in data:
            value = scaled if marked_count else regular
            if not check_kernel and not value:
                continue
            evals = [pow(x, k, p) for k in range(m)]
            for j, c in enumerate(cardinal(points, x, p)):
                scalar = weight*c % p
                if value:
                    for k, v in enumerate(evals):
                        mat[j][k] = (mat[j][k]+scalar*value*v) % p
                if check_kernel:
                    # Free evaluation for the grid polynomial at a marked
                    # node. At an unmarked node its value equals -g R.
                    if marked:
                        side[j][m+len(extra)] = scalar
                    else:
                        for k, v in enumerate(evals):
                            side[j][k] = (side[j][k]-scalar*regular*v) % p
            if check_kernel and marked:
                extra.append([(scaled*v) % p for v in evals]+[0]*marked_count)
    if marked_count:
        assert rank(mat, p) <= min(m, distinct)
    elif target:
        for j in range(m):
            mat[j][j] += qp
        assert rank(mat, p) <= poles
    if check_kernel:
        nullity = m+marked_count-rank(side+extra, p)
        assert nullity >= max(m-poles-nonpoles, marked_count-distinct)

def window(u, offset, D, p):
    """Signed distances scaled by D. Return regular part and p times pole part."""
    lo, hi = sorted((0, u))
    regular = scaled = 0
    singular = []
    for h in range(lo+(u-offset-lo) % D, hi, D):
        assert lo < h < hi
        if h % p:
            regular += D*pow(h, -1, p)
        else:
            assert abs(h) < p*p
            singular.append(h//p)
            scaled += D*pow(h//p, -1, p)
    sign = 1 if u > 0 else -1
    return sign*regular % p, sign*scaled % p, singular


@lru_cache(None)
def harmonics(p):
    partial = [0]
    for k in range(1, p):
        partial.append((partial[-1]+pow(k, -1, p)) % p)
    return partial


def check_prime(a, s, m, system_data, p, sample_rank):
    D, b, c, grids = system_data
    assert p > m and p*p > D*m and D % p
    y = F(p, D*m)
    target = (p-s) % D == 0 and A <= y <= RIGHT
    qp = (pow(a, p-1, p*p)-1)//p
    q = 1 if (p-s) % D == 0 else -1 if (p+s) % D == 0 else 0
    constants = 0
    inv = pow(p, -1, D)
    partial = harmonics(p)
    points = []
    if target:
        lower = F((D//2-1)*p, D) + m//4
        upper = F(p, 2) - m//3
        direction = 1 if upper > lower else -1
        points = range(int(min(lower, upper))+1, int(max(lower, upper))+1)
        assert abs(len(points)-abs(y-CENTER)*m) <= 1
    marked_count = nonpoles = 0
    residues = set()
    interpolation = []
    for z, v in grids:
        w = mod(v, p)
        hb = partial[((b-z)*inv % D)*p//D]
        hc = partial[((c-z)*inv % D)*p//D]
        constants += w*(hb-hc)
        data = []
        for j in range(-m//2, m//2):
            t = D*j+z
            x = (t-b)//2 % p
            reg_b, sc_b, mb = window(t-D*(m//3), b, D, p)
            reg_c, sc_c, mc = window(t+D*(m//4), c, D, p)
            assert all(i % 2 == 0 for i in mb)
            assert all(i % 2 == 1 for i in mc)
            if q and y > A:
                for j0 in mb:
                    rep = t-j0*p
                    assert (rep-b) % D == 0
                    assert -D*m//2+2*p <= rep <= D*m//3
                for j0 in mc:
                    rep = t-j0*p+q*p
                    assert (rep-b) % D == 0
                    if q == 1:
                        assert -D*m//2+2*p <= rep <= D*m//3
                    else:
                        assert -D*m//4-p <= rep <= D*m//2-2*p
            mark = bool(mb or mc)
            if mark:
                marked_count += 1
                residues.add(x)
            reg = (reg_b-reg_c) % p
            if sample_rank:
                data.append((x, mark, (sc_b-sc_c) % p, reg))
            if target:
                assert set(mb) <= {-2, -4} and set(mc) <= {-1, 3}
                assert len(mb) <= 1 and len(mc) <= 1
                pole = any((D*k+t) % p == 0 for k in points)
                assert pole == (bool(mb) != bool(mc)), (a, D, s, m, p, t)
                if not mark:
                    value = direction*sum(D*pow(D*k+t, -1, p) for k in points)
                    assert (reg-value+hb-hc) % p == 0
                elif not pole:
                    nonpoles += 1
        if sample_rank:
            interpolation.append((w, data))
    assert constants % p == qp, (a, D, s, p)
    assert min(m, len(residues)) <= m*cost(y)+4
    if q and y > A:
        assert len(residues) <= m*sign_cost(y, q)+2
    if target:
        assert marked_count+nonpoles <= m*marks(y)+4
        assert m-len(points)-marked_count-nonpoles >= m*(gain(y)-cost(y))-5
    if sample_rank and (marked_count or target):
        matrix_checks(interpolation, m, p, marked_count, len(residues), qp,
                      target, len(points), nonpoles)
    return (target, bool(marked_count), target and qp == 0)


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions to run these checks.")
    check_areas()
    # Include D=4 replaced by 8, both 2-adic cases for even a,
    # odd bases, composite moduli, both signs, and target Wieferich primes.
    cases = [(2, 4, 3), (3, 6, 5), (5, 5, 9), (7, 14, 3),
             (6, 8, 13), (-12, 24, 5), (18, 12, 1), (14, 28, 17),
             (-20, 5, 1), (44, 44, 9), (75, 15, 17), (-147, 42, 19),
             (180, 60, 29), (288, 12, 7), (10, 20, 7)]
    checks = ranks = scaled = targets = wieferich = marked_w = 0
    for a, d, s in cases:
        config = system(a, d, s)
        D = config[0]
        for m in (12, 24):
            for p in range(m+1, 2*D*m, 2):
                if p*p <= D*m or D % p == 0 or any(p % k == 0 for k in range(3, isqrt(p)+1, 2)):
                    continue
                # Retain every target Wieferich example for nullity tests.
                sample = (((p-s) % D == 0 and
                           (m == 12 or (p // D) % 5 == 0 or pow(a, p-1, p*p) == 1))
                          or p < m+20 or p % 17 == 1)
                target, marked, w = check_prime(a, s, m, config, p, sample)
                checks += 1
                ranks += sample and (marked or target)
                scaled += sample and marked
                targets += target
                wieferich += w
                marked_w += marked and w
    assert marked_w and wieferich > marked_w and ranks > scaled > 0
    print("Harmonic identities and mark bounds checked at", checks, "system-prime pairs.")
    print("Target shift and pole checks:", targets)
    print("Matrix rank checks:", ranks, "including", scaled, "reductions of p B.")
    print("Target Wieferich nullity checks:", wieferich, "including", marked_w, "with marks.")


if __name__ == "__main__":
    main()
