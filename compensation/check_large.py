#!/usr/bin/env python3
"""Check the large-prime profiles for the signed determinant at seven.

Uses rational arithmetic for intervals and areas. Checks small determinants
modulo p^2 with an artificial subtraction of 7 q_p(7) I to put the regular
constant in the Wieferich case. This last check concerns local ranks only.
"""
from fractions import Fraction as Q
from math import isqrt, prod

HALF = Q(1, 2)
GRIDS = (2, 10, 8)
WEIGHTS = (-4, -2, 6)
UNITS = (1, 3, 5, 9, 11, 13)


def positive(x):
    return max(0, x)


def profile(v, y):
    h1, h2, h3, h4, h5 = [positive(HALF-j*y) for j in range(1, 6)]
    if v == 1:
        return h1+h5, max(0, 1-y-h2-h4, 1-8*y)
    if v == 3:
        return h1+h2+h3+h4-2*h5, 0
    assert v == 5
    return h2+h3-2*h5, positive(HALF+2*y-positive(6*y-HALF))


def geometry(v, y):
    """Reconstruct the geometry directly from residues and window tests."""
    x = 14*y
    b, c = 7, 7-v
    z = [(b-v*i) % 14 for i in GRIDS]
    cuts = {0, x, b*y, c*y}
    for zi in z:
        cuts.update(((zi*y-HALF) % x, (zi*y+HALF) % x))
    cuts = sorted(cuts)
    k = common = nonpoles = mixed = 0
    for left, right in zip(cuts, cuts[1:]):
        length = right-left
        r = (left+right)/2
        pole = (c*y < r < b*y)
        marks = {}
        unmarked = 0
        for i, zi in zip(GRIDS, z):
            t = (zi*y-r+HALF) % x-HALF
            if t >= HALF:
                continue
            windows = []
            for endpoint in (b, c):
                d = (zi-endpoint) % 14
                assert 0 < d < 14
                if t > d*y or t < (d-14)*y:
                    windows.append(endpoint)
            if windows:
                marks[i] = windows
            else:
                unmarked += 1
            if v == 1 and pole:
                assert windows == [c if i == 2 else b]
        if marks:
            k += length
        if unmarked == 3:
            common += length
        if v == 1:
            if marks and not pole:
                assert len(marks) == 1
                nonpoles += length
            if pole and 2 in marks and len(marks) > 1:
                mixed += length
    gain = common
    if v == 1:
        assert nonpoles == positive(HALF-2*y)+positive(HALF-5*y)
        assert mixed == min(y, positive(HALF-4*y))
        gain = max(common, 1-y-nonpoles-mixed)
    assert (k, gain) == profile(v, y), (v, y, k, gain, profile(v, y))


def exact_areas():
    # A cut has form a*y + b/2 modulo 14*y with a integral, |b| <= 1.
    # Their relative order can change only at y = 1/j, 1 <= j <= 14
    # on y >= 1/14. Include the crossing of the two lower bounds for G_1.
    cuts = [Q(1, j) for j in range(14, 0, -1)]
    results = []
    for v in (1, 3, 5):
        for y in cuts+[Q(2)]:
            geometry(v, y)
        areas = [Q(0), Q(0)]
        for left, right in zip(cuts, cuts[1:]):
            for j in (1, 2):
                geometry(v, (j*left+(3-j)*right)/3)
            for i in range(2):
                areas[i] += 7*(right-left)*(profile(v, left)[i]+profile(v, right)[i])
        results.append(areas)
        print(f"v = {v}     cost {areas[0]}     gain {areas[1]}")
    assert results == [[Q(46, 35), Q(8025, 1456)], [Q(467, 240), 0],
                       [Q(487, 840), Q(149, 168)]]
    cost, gain = (sum(col)/3 for col in zip(*results))
    assert cost == Q(6451, 5040) and gain == Q(27949, 13104)
    assert gain-cost == Q(27941, 32760)
    print(f"means     cost {cost}     gain {gain}     net {gain-cost}")


def window(p, u, b):
    """Return p G(u/14, b/14) mod p^2 and whether the node is marked."""
    n = p*p
    sign = 1 if u > 0 else -1
    start = (sign*(u-b)-1) % 14+1
    value = 0
    marked = False
    for j in range(start, abs(u), 14):
        if j % p:
            value += 14*p*pow(j, -1, p)
        else:
            marked = True
            value += 14*pow(j//p, -1, n)
    return value % n, marked


def smith_counts(matrix, p):
    """Counts of unit exponents and of exponents >= 2, over Z/p^2."""
    a = [row[:] for row in matrix]
    n = len(a)
    units = 0
    for modulus in (p*p, p):
        count = 0
        while a:
            pivot = next(((i, j) for i, row in enumerate(a)
                          for j, entry in enumerate(row) if entry % p), None)
            if pivot is None:
                break
            i, j = pivot
            row = a.pop(i)
            inverse = pow(row.pop(j), -1, modulus)
            row = [(x*inverse) % modulus for x in row]
            for i, line in enumerate(a):
                scalar = line.pop(j)
                a[i] = [(x-scalar*y) % modulus for x, y in zip(line, row)]
            count += 1
        if modulus == p*p:
            units = count
            a = [[x//p for x in line] for line in a]
        else:
            return units, n-units-count


def add_grid(matrix, nodes, p, weight):
    """Interpolate using the variable 14t and Lagrange cardinal polynomials."""
    m = len(nodes)
    n = p*p
    for u, value in nodes.items():
        coeffs = [1]
        den = 1
        for w in nodes:
            if w != u:
                den = den*(u-w) % n
                coeffs = [(x-w*y) % n for x, y in
                          zip([0]+coeffs, coeffs+[0])]
        jth = weight*value*pow(den, -1, n) % n
        for j in range(m):
            for i, a in enumerate(coeffs):
                matrix[i][j] = (matrix[i][j]+jth*a) % n
            jth = jth*u % n


def finite_test(p, m, s):
    v = s*pow(p, -1, 14) % 14
    # Reflect simultaneously if needed. This is exact since no z_i is integral.
    if v > 7:
        s, v = -s, 14-v
    assert v in (1, 3, 5)
    q = (pow(7, p-1, p*p)-1)//p
    b, c = 7, (6*s) % 14
    h = [sum(pow(j, -1, p) for j in range(1, 1+p*i//14)) % p
         for i in range(14)]
    constants = [h[v*i % 14]-h[v*(i-1) % 14] for i in GRIDS]
    assert (sum(w*a for w, a in zip(WEIGHTS, constants))+7*q) % p == 0
    matrix = [[0]*m for _ in range(m)]
    hits = {}
    shared = {}
    poles = {r for r in range(p) if 6*p < 14*r < 7*p}
    for i, coeff, const in zip(GRIDS, WEIGHTS, constants):
        z = (7-s*i) % 14
        zi = (7-v*i) % 14
        nodes = {}
        for j in range(-m//2, m//2):
            u = 14*j+z
            r = (-u*pow(14, -1, p)) % p
            g1, t1 = window(p, u, b)
            g2, t2 = window(p, u, c)
            val = (g1-g2) % (p*p)
            nodes[u] = val
            if t1 or t2:
                hits.setdefault(r, []).append(i)
                assert val % p
            else:
                assert val % p == 0
                shared.setdefault(r, []).append((val//p+const) % p)
            if v == 1:
                if r in poles:
                    assert u+14*r == p*zi
                    assert (t1, t2) == (i != 2, i == 2)
                    assert (val*(zi-(6 if i == 2 else 7))-14) % p == 0
                elif not (t1 or t2):
                    fx = sum(14*pow(u+14*a, -1, p) for a in poles)
                    assert (val//p-fx+const) % p == 0
        add_grid(matrix, nodes, p, coeff)
    assert all(len(set(values)) == 1 for values in shared.values())
    common = sum(len(values) == 3 for values in shared.values())
    k = len(hits)
    gain = common
    if v == 1:
        assert all(len(values) == 1 for r, values in hits.items() if r not in poles)
        mixed = sum(2 in hits.get(r, []) and len(hits[r]) >= 2 for r in poles)
        gain = max(common, m-len(poles.union(hits))-mixed)
    expected_cost, expected_gain = profile(v, Q(p, 14*m))
    assert abs(k-m*expected_cost) < 6
    assert abs(gain-m*expected_gain) < 6
    # pB_m has a negative exponent of B_m for each unit pivot.
    negative, _ = smith_counts(matrix, p)
    assert negative <= k
    for j in range(m):
        matrix[j][j] = (matrix[j][j]-7*p*q) % (p*p)
    second_negative, positive = smith_counts(matrix, p)
    assert negative == second_negative
    assert positive-negative >= gain-k, (m, p, s, negative, positive, gain, k)
    return (positive-negative)-(gain-k)


def finite_checks():
    samples = 0
    tight = 0
    for m in (18, 24):
        for p in range(m+1, 14*m):
            if any(p % d == 0 for d in range(2, isqrt(p)+1)):
                continue
            for s in (1, 3, 5):
                diff = finite_test(p, m, s)
                samples += 1
                tight += (diff == 0)
    print(f"local rank checks {samples}     equality through two Smith levels {tight}")


if __name__ == "__main__":
    exact_areas()
    finite_checks()
