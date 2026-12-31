"""Exact finite checks for the shifted base-three determinant in three.tex.

No third-party dependencies. Run with python3 check_three.py.
"""
from fractions import Fraction as F
from math import isqrt

HALF = F(1, 2)
THIRD = F(1, 3)
QUARTER = F(1, 4)
SIXTH = F(1, 6)


def length(interval):
    return max(0, interval[1] - interval[0])


def intersect(a, b):
    return max(a[0], b[0]), min(a[1], b[1])


def cuts(q, z):
    """Affine lower and upper cuts for each of the two endpoints."""
    for endpoint, shift in ((q*THIRD, -THIRD), (q*SIXTH, QUARTER)):
        y = (endpoint-z) % 1
        yield (-shift, -y), (-shift, 1-y)


def actual(x, q):
    """Measure marks, duplicates and double crossings directly on the grids."""
    box = (-HALF, HALF)
    grids = []
    both = 0
    for z in (0, (2*q*THIRD) % 1):
        endpoints = []
        for (a, b), (c, d) in cuts(q, z):
            endpoints.append((intersect(box, (-HALF, a+b*x)),
                              intersect(box, (c+d*x, HALF))))
        left = (-HALF, max(e[0][1] for e in endpoints))
        right = (min(e[1][0] for e in endpoints), HALF)
        assert left[1] <= right[0]
        both += sum(length(intersect(i, j)) for i in endpoints[0] for j in endpoints[1])
        grids.append((left, right))
    moves = (z*x, (z-1)*x)
    duplicates = sum(length(intersect((a+v, b+v), j))
                     for a, b in grids[0] for v in moves for j in grids[1])
    return [length(i) for grid in grids for i in grid] + [duplicates, both]


def predicted(x, q):
    a, j, v, r, n, u = (max(0, b-c*x) for b, c in (
        (5*SIXTH, THIRD), (5*SIXTH, 2*THIRD), (3*QUARTER, HALF),
        (3*QUARTER, SIXTH), (QUARTER, SIXTH), (1, 2*THIRD)))
    if q == 1:
        return [a, 0, j, v, j+v, n]
    return [j, r, a, v, j+v+u, 0]


def profile(x):
    # Right-hand limit at one for the first trapezoid.
    if x <= 5*QUARTER:
        return 3*x/2 - F(17, 12)
    if x <= 3*HALF:
        return 5*x/6 - F(7, 12)
    return max(0, 1 - abs(x/6 - F(7, 12)))


def check_areas():
    knots = {F(1), 5*QUARTER, 3*HALF, 5*HALF, 7*HALF, 9*HALF, 19*HALF}
    # All lengths are affine between crossings of the endpoint lines,
    # the two edges of the grid, and their translates by the grid gaps.
    for q in (1, -1):
        lines = {(-HALF, F(0)), (HALF, F(0))}
        for z in (0, (2*q*THIRD) % 1):
            for pair in cuts(q, z):
                lines.update(pair)
        lines |= {(a, b+v) for a, b in lines for v in (z, z-1)}
        for a, b in lines:
            for c, d in lines:
                if b != d:
                    x = (a-c)/(d-b)
                    if 1 < x < 19*HALF:
                        knots.add(x)
    grid = []
    for x in sorted(knots):
        row = []
        for q in (1, -1):
            marks = actual(x, q)
            assert marks == predicted(x, q), (x, q, marks)
            dup, both = marks[-2:]
            row.append(sum(marks[:4])-dup)
            if q == 1:
                assert profile(x) == 1 - abs(x/6 - F(7, 12)) - dup - both
        grid.append((x, row+[profile(x)]))
    areas = [sum((x2-x1)*(v1[i]+v2[i])/2
                 for (x1, v1), (x2, v2) in zip(grid, grid[1:]))
             for i in range(3)]
    assert areas == [F(3, 8), F(21, 16), F(39, 8)]
    for x in (F(1), 5*QUARTER, 3*HALF, F(19, 10)):
        assert profile(x) + profile(5*x) <= 1
    # log 3 = 2 atanh(1/2), with a geometric tail.
    log_upper = 2*sum(F(1, j*2**j) for j in range(1, 20, 2)) + F(8, 3*21*2**21)
    margin = areas[2]/2 - 1 - sum(areas[:2])/2 - 3*log_upper/8
    assert margin == F(19, 32) - 3*log_upper/8
    assert 5*margin/38 > F("0.02391")
    assert margin/areas[2] > F("0.03728")
    print("Areas for W_1, W_-1 and P_3", *(str(a) for a in areas))

def window(t6, r6, p):
    """List signed window denominators in units of 1/6."""
    low, high = sorted((0, t6))
    marked = False
    total = 0
    for h in range(low + (t6-r6-low) % 6, high, 6):
        assert low < h < high
        if h % p == 0:
            marked = True
        else:
            total += 6*pow(h, -1, p)
    return marked, (total if t6 >= 0 else -total) % p


def check_prime(m, p, sigma):
    q = 1 if p*sigma % 6 == 1 else -1
    x = F(p, m)
    b6, c6 = (2*sigma) % 6, sigma % 6
    residues = []
    double = 0
    if q == 1:
        lo, hi = F(p, 6)+m//4, F(p, 3)-m//3
        sign = 1 if hi > lo else -1
        points = range(int(min(lo, hi))+1, int(max(lo, hi))+1)
        constants = {}
        for z in (0, 2*THIRD):
            def harmonic(u):
                return sum(pow(i, -1, p) for i in range(1, int(p*(u % 1))+1))
            constants[z] = (harmonic(THIRD-z)-harmonic(SIXTH-z)) % p
        qp = pow(3, p-1, p*p)//p
        assert (2*(constants[0]-constants[2*THIRD])-3*qp) % p == 0
    for w3 in (0, 2*sigma % 3):
        z = F(w3*p, 3) % 1
        for k in range(-m//2, m//2):
            t3 = 3*k+w3
            bits = [window(2*t3-2*m, b6, p),
                    window(2*t3+3*m//2, c6, p)]
            for ((a, b), (c, d)), (mark, _) in zip(cuts(q, z), bits):
                assert mark == (F(t3, 3*m) < a+b*x or F(t3, 3*m) > c+d*x)
            (mb, vb), (mc, vc) = bits
            if mb or mc:
                residues.append(t3 % p)
                double += int(mb and mc)
            if q == 1:
                pole = any((3*v+t3) % p == 0 for v in points)
                assert pole == (mb != mc)
                if not (mb or mc):
                    direct = sign*sum(3*pow(3*v+t3, -1, p) for v in points)
                    assert (vb-vc-direct+constants[z]) % p == 0, (m, p, sigma, t3)
    pred = predicted(x, q)
    assert abs(len(residues)-m*sum(pred[:4])) <= 4
    assert abs(len(residues)-len(set(residues))-m*pred[4]) <= 3
    assert abs(double-m*pred[5]) <= 1


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    check_areas()
    count = 0
    for m in (12, 24, 36, 60, 84):
        for p in range(m+1, 10*m, 2):
            if any(p % d == 0 for d in range(3, isqrt(p)+1, 2)):
                continue
            for sigma in (1, -1):
                check_prime(m, p, sigma)
                count += 1
    print("Direct window and residue checks passed for", count, "triples (m,p,sigma).")


if __name__ == "__main__":
    main()
