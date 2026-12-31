"""Exact checks of the four shifted determinant profiles in singlecost.tex."""
from fractions import Fraction as Q
from math import isqrt

HALF = Q(1, 2)
QUARTER = Q(1, 4)
CLASSES = (1, 5, 7, 11)


def length(interval):
    return max(0, interval[1] - interval[0])


def intersection(first, second):
    return max(first[0], second[0]), min(first[1], second[1])


def union(intervals):
    out = []
    for a, b in sorted(intervals):
        if a >= b:
            continue
        if out and a <= out[-1][1]:
            out[-1] = (out[-1][0], max(out[-1][1], b))
        else:
            out.append((a, b))
    return out


def thresholds(q, z):
    """Pairs (constant, slope) of the two cuts for each translated endpoint."""
    for residue, shift in ((Q(q, 4), -QUARTER), (Q(q, 6), QUARTER)):
        y = (residue - z) % 1
        yield (-shift, -y), (-shift, 1-y)


def raw(x, q):
    """Form actual interval unions and intersect the two grids after translation."""
    box = (-HALF, HALF)
    grids = []
    nonpoles = Q(0)
    for z in (0, HALF):
        marked = []
        for (a, b), (c, d) in thresholds(q, z):
            marked.extend([intersection(box, (-HALF, a+b*x)),
                           intersection(box, (c+d*x, HALF))])
        grids.append(union(marked))
        if q == 1:
            ends = (z*x-(x/4-QUARTER), z*x-(x/6+QUARTER))
            pole = intersection(box, (min(ends), max(ends)))
            overlap = sum(length(intersection(pole, u)) for u in grids[-1])
            assert overlap == length(pole)
            nonpoles += sum(map(length, grids[-1])) - overlap
    dup = sum(length(intersection(u, (a+move, b+move)))
              for u in grids[0] for a, b in grids[1] for move in (-x/2, x/2))
    cost = sum(length(i) for grid in grids for i in grid) - dup
    return cost, dup, nonpoles


def predicted(x, q):
    a, v, n, r, j, u = (max(0, c-x*d) for c, d in (
        (3*QUARTER, QUARTER), (3*QUARTER, Q(1, 3)), (QUARTER, Q(1, 6)),
        (3*QUARTER, Q(1, 6)), (3*QUARTER, Q(2, 3)), (1, HALF)))
    return {
        1: (a+v-u+n, u-n, n),
        5: (min(1, a+r), j, 0),
        7: (n+a+v, 0, 0),
        11: (a+r-u, u+j, 0),
    }[q]


def gain(x):
    # At x=1 use the right-hand limit in the first trapezoid.
    if x <= 2:
        return 7*x/12 - HALF
    if x <= 6:
        return HALF + x/12
    return max(0, 3*HALF - x/12)


def check_areas():
    # In each cell between crossings, all contributing endpoints, maxima,
    # minima and interval lengths are affine. Include both translated boxes.
    knots = {Q(x) for x in (1, 2, 3, 6, 18)}
    knots.update((Q(6, 5), Q(3, 2), Q(9, 2), Q(9, 4), Q(9, 8)))
    for q in CLASSES:
        lines = {(-HALF, Q(0)), (HALF, Q(0))}
        for z in (0, HALF):
            for cuts in thresholds(q, z):
                lines.update(cuts)
        lines |= {(a, b+shift) for a, b in lines for shift in (-HALF, HALF)}
        for a, b in lines:
            for c, d in lines:
                if b != d:
                    x = (a-c) / (d-b)
                    if 1 < x < 18:
                        knots.add(x)
    values = []
    for x in sorted(knots):
        row = []
        for q in CLASSES:
            cost, dup, nonpoles = raw(x, q)
            assert (cost, dup, nonpoles) == predicted(x, q), (x, q)
            if q == 1:
                assert 1 - abs(x/12 - HALF) - nonpoles - dup == gain(x)
            row.append(cost)
        values.append((x, row+[gain(x)]))
    areas = [sum((x2-x1)*(y1[j]+y2[j])/2
                 for (x1, y1), (x2, y2) in zip(values, values[1:]))
             for j in range(5)]
    assert areas == [Q(17, 32), Q(121, 80), Q(25, 32), Q(61, 48), Q(233, 24)]
    assert sum(areas[:4])/4 == Q(983, 960)
    # log 2 = 2 atanh(1/3). Bound the tail geometrically.
    log_bound = 2*sum(Q(1, k*3**k) for k in range(1, 20, 2)) + Q(9, 4*21*3**21)
    margin = areas[-1]/4 - 1 - sum(areas[:4])/4 - log_bound/2
    assert 7*margin/108 > Q("0.003665") and margin/areas[-1] > Q("0.00582")
    print("W_1, W_5, W_7, W_11 and P areas", *(str(a) for a in areas))

def window(u12, offset12, p):
    """Return the mark bit and the regular sum, using integer units of 1/12."""
    low, high = sorted((0, u12))
    marked = False
    total = 0
    for h in range(low + (u12-offset12-low) % 12, high, 12):
        assert low < h < high
        if h % p == 0:
            marked = True
        else:
            total += 12*pow(h, -1, p)
    return marked, (total if u12 >= 0 else -total) % p


def check_prime(m, p, r):
    q = (p*r) % 12
    x = Q(p, m)
    marked = []
    nonpoles = 0
    b, c = Q(r, 4) % 1, Q(r, 6) % 1
    B, C = Q(q, 4) % 1, Q(q, 6) % 1
    assert (p*B-b).denominator == (p*C-c).denominator == 1
    if q == 1:
        low, high = C*p + m//4, B*p - m//4
        sign = 1 if high > low else -1
        points = range(int(min(low, high))+1, int(max(low, high))+1)
        assert all(0 < 2*v < p for v in points)
        constants = {}
        for z in (0, HALF):
            def harmonic(y):
                return sum(pow(j, -1, p) for j in range(1, int(p*((y-z) % 1))+1))
            constants[z] = (harmonic(B)-harmonic(C)) % p
        assert (constants[0]-constants[HALF]) % p == 2*(pow(2, p-1, p*p)//p) % p
    for j in range(-m, m):
        t = Q(j, 2)
        z = t % 1
        ub, vb = window(6*j-3*m, int(12*b), p)
        uc, vc = window(6*j+3*m, int(12*c), p)
        for bit, ((a, b1), (c1, d)) in zip((ub, uc), thresholds(q, z)):
            assert bit == (t/m < a+b1*x or t/m > c1+d*x)
        if ub or uc:
            marked.append(j % p)
        if q == 1:
            pole = any((2*v+j) % p == 0 for v in points)
            assert pole == (ub != uc)
            if ub or uc:
                nonpoles += int(not pole)
            else:
                direct = sign*sum(2*pow(2*v+j, -1, p) for v in points)
                assert (vb-vc-direct+constants[z]) % p == 0, (m, p, r, j)
    cost, dup, n = predicted(x, q)
    assert abs(len(set(marked))-m*cost) <= 6
    assert abs(len(marked)-len(set(marked))-m*dup) <= 3
    assert abs(nonpoles-m*n) <= 1


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    check_areas()
    count = 0
    for m in (8, 12, 20, 36, 60):
        for p in range(m+1, 19*m, 2):
            if any(p % d == 0 for d in range(3, isqrt(p)+1, 2)):
                continue
            for r in CLASSES:
                check_prime(m, p, r)
                count += 1
    print("Direct signed window checks passed for", count, "triples (m,p,r).")


if __name__ == "__main__":
    main()
