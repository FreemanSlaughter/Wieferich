"""Exact checks for moving.tex. Only the standard library is required."""
from fractions import Fraction as Q
from math import gcd, isqrt, lcm


def residue(x, p):
    return x.numerator * pow(x.denominator, -1, p) % p


def matrix(m, eps):
    """Use direct windows, checking the cancelled list separately."""
    a = Q(1, 4) if eps == -1 else Q(3, 4)
    n = m // 2
    u_range = range(1, m + 1)
    g, dg = {}, {}
    for u in u_range:
        t = Q(u, 2)

        def window(r, j):
            return sum((1 / h**j for k in range(-n - 1, 2) for r0 in (-r, r)
                        if 0 < (h := t + k + r0) < t), Q(0))

        def correction(j):
            return sum(1 / (k-a+t)**j + (-1)**(j-1) / (k-a-t)**j
                       for k in range(1, n + 1))

        for j in (1, 2):
            direct = window(a, j) + correction(j)
            comp = sum(s**(j-1) / h**j
                       for s in (1, -1) for k in range(-n, n + 1)
                       if 0 < (h := s*t - a + k) < n + s*t)
            assert direct == comp
            if j == 1:
                g[u] = direct - window(Q(1, 6), j)
            else:
                dg[u] = -(direct - window(Q(1, 6), j))
    mat = [[(g[u] - g[v]) / (v*v-u*u) if u != v else -dg[u]/(4*u)
            for v in u_range] for u in u_range]
    return mat, g, dg


def determinant(mat):
    den = lcm(*(x.denominator for row in mat for x in row))
    a = [[int(den*x) for x in row] for row in mat]
    prev = 1
    for k in range(len(a) - 1):
        pivot = a[k][k]
        assert pivot
        for i in range(k+1, len(a)):
            for j in range(k+1, len(a)):
                num = pivot*a[i][j] - a[k][j]*a[i][k]
                assert num % prev == 0
                a[i][j] = num // prev
        prev = pivot
    return Q(a[-1][-1], den**len(a))


def v2(x):
    def val(t):
        return (t & -t).bit_length() - 1
    assert x
    return val(x.numerator) - val(x.denominator)


def marks(m, eps, p):
    out = set()
    for u in range(1, m+1):
        primary = (u % 2 == 0) == (p % 4 == eps % 4)
        if p < 2*m:
            take = primary or u >= p-m or (u % 2 == 0 and 3*u > p)
        else:
            take = 2*(u+m) > p if primary else u % 2 == 0 and 3*u > p
        if take:
            out.add(u)
    return out


def gram(m, eps, p, indices, mat, g, dg):
    """Check the Gram formula, subtracting the correction outside W."""
    assert p % 4 == eps % 4 and p > 3*m
    marked = marks(m, eps, p)
    eta = 1 if p > 6*m else -1
    S = [s for s in range(1, p//4+1)
         if (6*s-p)*(4*s-p+2*m) < 0]

    def H(r):
        return sum(pow(j, -1, p) for j in range(1, int(p*(r % 1))+1)) % p
    c = [sum(H(Q(1,4) + s*z) - H(Q(1,6) + s*z)
             for s in (1, -1)) % p for z in (0, Q(1,2))]
    q = (pow(2, p-1, p*p)-1)//p
    assert (c[0]-c[1]-4*q) % p == 0
    rows = {}
    for u in indices:
        t = residue(Q(u,2), p)
        if u in marked:
            assert eta == -1 and t in S
            assert residue(p*g[u], p) == 4 % p
            assert residue(p*p*dg[u], p) == -16 % p
            rows[u] = [-2*pow(t,-1,p) if s == t else 0 for s in S]
        else:
            rows[u] = [pow(s*s-t*t, -1, p) for s in S]
            assert (residue(g[u],p) + c[u % 2]
                    - eta*sum(2*s*r for s,r in zip(S, rows[u]))) % p == 0
    for u in indices:
        for v in indices:
            lhs = mat[u-1][v-1]*p**((u in marked)+(v in marked))
            if u != v and u not in marked and v not in marked:
                lhs += Q(c[u%2]-c[v%2], v*v-u*u)
            rhs = sum(s*a*b for s,a,b in zip(S,rows[u],rows[v]))
            assert (2*residue(lhs, p)+eta*rhs) % p == 0
    return len(marked)


def test():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    dets = gram_cases = integral_cases = marked = 0
    for m in (4, 6, 10, 14, 20, 30, 40):
        for eps in (1, -1):
            mat, g, dg = matrix(m, eps)
            d = determinant(mat)
            assert d and v2(d) >= m*m-10*m*m.bit_length()
            dets += 1
            for p in range(5, 18*m, 2):
                if any(p % i == 0 for i in range(2, isqrt(p) + 1)):
                    continue
                if p <= isqrt(4*m):
                    continue
                selected = marks(m, eps, p) if p > m else set()
                for u, row in enumerate(mat, 1):
                    for v, a in enumerate(row, 1):
                        exp = ((u in selected)+(v in selected) if p > m
                               else 2 + int(u % p == 0))
                        assert (a*p**exp).denominator % p != 0
                integral_cases += 1
                if p > 3*m and p % 4 == eps % 4:
                    marked += gram(m, eps, p, range(1,m+1), mat, g, dg)
                    gram_cases += 1
    print(f'{dets} determinants, {integral_cases} integrality checks, '
          f'{gram_cases} Gram cases, {marked} scaled poles')
    assert marked > 0
    # Check the same formulas on actual base-two Wieferich primes.
    for p, m, eps in ((1093, 80, 1), (3511, 200, -1)):
        assert pow(2, p-1, p*p) == 1
        mat, g, dg = matrix(m, eps)
        indices = sorted(set(range(1, m+1, 7)) | {2, m-1, m})
        gram(m, eps, p, indices, mat, g, dg)
        print(f'Gram identity at p={p}, m={m} on {len(indices)} sampled nodes')

    def area(knots):
        return sum((v+w)*(y-x)*Q(1,2) for (x,v),(y,w) in zip(knots,knots[1:]))
    cost = 2 + area([(1,2),(Q(3,2),Q(3,2)),(2,Q(7,6)),(3,Q(1,2)),(4,0)])
    gain = area([(3,Q(3,4)),(6,1),(18,0)]) / 2
    assert cost == Q(37,8) and gain == Q(69,16)
    low = sum(Q(2, (2*k+1)*3**(2*k+1)) for k in range(10)) - cost + gain
    assert 5*low/72 > Q('0.02643') and low*8/69 > Q('0.04413')
    print(f'Cost before 2-adic saving {cost}, gain {gain}')


if __name__ == '__main__':
    test()
