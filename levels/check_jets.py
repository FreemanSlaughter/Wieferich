"""First and second levels for p > m. All lengths are in units of p."""
from math import floor, lcm
from check_obstruction import (INDICES, P_ROWS, Q, basis, certificate, harmonic,
                               orthogonal, primitive)


def intervals(v, t):
    h = Q(v, 14)
    shifts = [Q(v*i % 14, 14) for i in INDICES]
    cuts = {Q(0), Q(1), h}
    for a in shifts:
        cuts.update(((a-t/2) % 1, (a+t/2) % 1))
    cuts = sorted(cuts)
    for l, u in zip(cuts, cuts[1:]):
        x = (l+u)/2
        data = []
        for j, a in enumerate(shifts):
            start = 1+floor(a-x-t/2)
            stop = 1+floor(a-x+t/2)
            for n in range(start, stop):
                A = harmonic(n, a)-harmonic(n-(x < h)+(a < h), (a-h) % 1)
                data.append((j, n-a, A))
        yield u-l, int(x < h), data


def expected(v, t):
    def H(j):
        return max(Q(0), t/2-Q(j, 14))
    K = {1: H(1)+H(5), 3: sum(H(i) for i in (1, 2, 3, 4))-2*H(5),
         5: H(2)+H(3)-2*H(5)}[v]
    G = {1: max(0, t-Q(1, 14)-H(2)-H(4), t-Q(8, 14)), 3: Q(0),
         5: max(0, t/2+Q(2, 14)-max(0, Q(6, 14)-t/2))}[v]
    d = max(0, min(t-Q(9, 14), Q(1, 14), (1-t)/2)) if v == 5 else Q(0)
    return K, G, d


def integers(row):
    d = lcm(*(x.denominator for x in row))
    return tuple(int(x*d) for x in row)


def rank(rows):
    return len(basis(map(integers, rows)))


def special_lines(z, data):
    """Kernels on which the rank after adjoining a line can drop."""
    rows = [P_ROWS[i] for i, _, _ in data]
    columns = [[A for i, d, A in data], [z-d*A for i, d, A in data]]
    if not any(columns[0]):
        yield from rows
        return
    # Pad by zeros to use the same three-dimensional annihilator routine.
    pad = 3-len(rows)
    annihilator = orthogonal(basis(integers(r+[0]*pad) for r in columns))
    for a in annihilator:
        yield tuple(sum(b*c for b, c in zip(a, col)) for col in zip(*rows))


def jets(v, t):
    parts = list(intervals(v, t))
    k = e = J = forced = 0
    lines = {(1, 1)}
    for length, z, data in parts:
        if any(A for _, _, A in data):
            k += length
        else:
            e += z*length
            J += length*(len(data) == 3)
            if len(data) == 3:
                assert all(d == -Q(v*INDICES[i] % 14, 14) for i, d, A in data)
        ratios = {A/(Q(1), Q(-1), Q(1, 3))[i] for i, _, A in data}
        if 0 in ratios or len(ratios) > 1:
            forced += length
        for a, b in special_lines(z, data):
            if a or b:
                lines.add(primitive([b, -a]))

    def excess(W):
        E = t*(1+len(W))
        for length, z, data in parts:
            rows = [tuple(sum(a*b for a, b in zip(P_ROWS[i], w)) for w in W)
                    for i, d, A in data]
            if any(A for _, _, A in data):
                cost = rank([row+(z-d*A, A) for row, (i, d, A) in zip(rows, data)])
            elif z and rank(W+((1, 1),)) > len(W):
                cost = 1+rank([row+(1,) for row in rows])
            else:
                cost = rank(rows)
            E -= length*cost
        return E

    best = max(0, excess(()), *(excess((w,)) for w in lines), excess(((1, 0), (0, 1))))
    return k, e, J, forced, best


def verify():
    for v in (1, 3, 5):
        for j in range(29):
            t = Q(j, 28)
            k, e, J, forced, best = jets(v, t)
            K, G, d = expected(v, t)
            nu = certificate(v, 0, t)
            assert k == K and k <= t and t+e <= 1
            assert nu == max(t-k, J) == t-K+d
            assert max(best, d) == G, (v, t, best, d, G)
            if v == 5 and t >= Q(9, 14):
                assert 2*J >= t and forced >= t
        print(f"v={v}  first and second level formulas checked at 29 rational points")
    # m-normalized adjustment in the pair |v| = 5.
    def price(x):
        return x*expected(5, 1/x)[2]
    cuts = [Q(14, j) for j in range(14, 8, -1)]
    return sum((b-a)*(price(a)+price(b))/6 for a, b in zip(cuts, cuts[1:]))


if __name__ == '__main__':
    print('mean large-prime adjustment', verify())
