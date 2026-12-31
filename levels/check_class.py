"""Exact area of the marked residues for the three displaced grids at D = 14."""
from fractions import Fraction as Q
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'compensation'))
from check_large import GRIDS, UNITS
from check_progressions import band, window

D = 14
low, high = Q(1, D), Q(1)


def intervals(v):
    # Endpoints are affine functions a + b*y, y=p/(14m).
    for i in GRIDS:
        for r, cut in [(0, Q(5, 12)), (1, -Q(5, 24))]:
            j = v*(r-i) % D
            assert j
            # Translate c marks to half-integers using the least
            # absolute representative. Include wraparound copies.
            delta = r*(v if v < 7 else v-D)
            for a in (delta-D, delta, delta+D):
                yield (cut, a), (Q(1, 2), a-j)
                yield (-Q(1, 2), D-j+a), (cut, a)


def union(v, y):
    segs = []
    for (a, b), (c, d) in intervals(v):
        l, u = a+b*y, c+d*y
        l, u = max(-7*y, l), min(7*y, u)
        if l >= u:
            continue
        segs.append((l, u))
    x = -7*y
    total = Q(0)
    for l, u in sorted(segs):
        total += max(0, u-max(x, l))
        x = max(x, u)
    return total


def area(v):
    endpoints = set(t for ab in intervals(v) for t in ab)
    endpoints.update([(Q(0), -7), (Q(0), 7)])
    cuts = {low, high}
    for a, b in endpoints:
        for c, d in endpoints:
            if d != b and low < (a-c)/(d-b) < high:
                cuts.add((a-c)/(d-b))
    cuts = sorted(cuts)
    ans = Q(0)
    for a, b in zip(cuts, cuts[1:]):
        assert union(v, a)+union(v, b) == 2*union(v, (a+b)/2), (v,a,b)
        l, u = sorted((union(v, a), union(v, b)))
        if l >= 1:
            ans += b-a
        elif u <= 1:
            ans += (b-a)*(l+u)/2
        else:
            ans += (b-a)*(1-(1-l)**2/(2*(u-l)))
    return ans


def check_labels():
    cases = 0
    for m in (24, 48, 96):
        for p in (29, 31, 41, 53, 59, 73, 97, 101, 103, 113, 137, 173, 193, 239, 307, 421, 521, 881):
            if p <= m:
                continue
            for v in UNITS:
                s = p*v % D
                observed = set()
                for i in GRIDS:
                    for k in range(-m//2, m//2):
                        u = k*D+(7-s*i) % D
                        if (window(p, D, u-D*(5*m//12), 7)[1] or
                                window(p, D, u+D*(5*m//24), (7-s) % D)[1]):
                            observed.add(u % p)
                # x runs over half-integers in (-p/2, p/2].
                predicted = set()
                for (a, b), (c, d) in intervals(v):
                    left = 14*m*a+b*p
                    right = 14*m*c+d*p
                    if left < right:
                        predicted.update(x % p for x in range(-7*p+14, 7*p+1, 14)
                                         if left < x < right)
                assert observed == predicted, (m, p, v, observed ^ predicted)
                assert abs(len(observed)-m*union(v, Q(p, 14*m))) <= 12
                cases += 1
    print('Exact sets of marked residues checked:', cases)


if __name__ == '__main__':
    check_labels()
    areas = [area(v) for v in UNITS]
    assert all(union(v, high) == 0 for v in UNITS)
    print('Areas above m in order', UNITS, ':', *areas)
    savings = sum(band(14, q)[0] for q in (1, -1))
    coeff = 1+Q(14, 6)*(sum(areas)-savings)
    threshold = Q(14, 6)*Q(577, 756)
    print('Small-prime areas saved', savings)
    print('Height excluding seven', coeff, float(coeff))
    print('Generic threshold', threshold, float(threshold))
    assert coeff == Q(7572989, 2280960)

    def lift(y):
        return 1-abs(y-Q(5, 8))-max(0, Q(7, 24)-y)
    def net(y):
        return lift(y)-max(0, Q(11, 12)-2*y)
    def integral(f, start):
        cuts = [start, Q(7, 24), Q(11, 24), Q(5, 8), Q(13, 8)]
        return sum((b-a)*(f(a)+f(b))/2 for a, b in zip(cuts, cuts[1:]))
    assert net(Q(5, 24)) == 0
    assert integral(net, Q(5, 24)) == Q(55, 72)
    assert integral(lift, Q(17, 120)) == Q(3079, 3600)
    print('Improved numerator and signed thresholds', Q(385, 216), Q(21553, 10800))
