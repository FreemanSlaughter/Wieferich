"""Exact check for the base-2 combination of 50 dilates.

Analytic inputs from Vitaliy Ogarko, "More than one third of primes are
non-Wieferich", https://arxiv.org/abs/2612.36233v2, Sections 8.1-8.4.
For the seven larger parameters the lower cutoff in the integral
is alpha/65536. Run verify_costs.py to recompute all cost bounds.
The decimals below are interpreted as exact rational numbers.
"""
from fractions import Fraction as Q

# Parameter and upper bound for the cost in units of 10**(-11).
COSTS = """\
d0 235823683802
0.444375131262 219001002074
0.436244529626 220031958633
0.437155700616 219917368304
0.436929727674 219945810429
0.436980254422 219939452150
0.436975889047 219940001517
0.436977474282 219939802021
"""

# Parameter, scale, coefficient.
TABLE = """\
0.444375131262 9.361526114443 0.641382029343
d0 9.685800451228 1.015012769903
0.436244529626 52.975072757308 0.539227002403
d0 54.681585882175 0.745787221076
d0 56.620142688069 0.343397386751
0.437155700616 305.237906363625 0.560761523210
d0 315.147272732674 0.674473306814
d0 325.060314179715 0.398475476915
0.436929727674 1754.818586153503 0.555949140232
d0 1811.669782437900 0.689190956326
d0 1870.452423052463 0.387378329839
0.436980254422 10094.154189700714 0.556880841392
d0 10421.332028612140 0.686029865050
d0 10757.094850952602 0.389853750369
0.436975889047 58058.397181090004 0.556917692109
d0 59940.150409488408 0.686428239645
d0 61874.760110886018 0.389420379247
0.436977474282 333932.444128187606 0.556660520992
d0 344752.684835349559 0.686699082643
d0 355897.801625335182 0.389386895118
"""

D0 = Q(808, 9951)


def parameter(token):
    return D0 if token == "d0" else Q(token)


R = {parameter(d): Q(int(r), 10**11) for d, r in
     (line.split() for line in COSTS.splitlines())}


def profile(d, t):
    if d == D0:
        return max(0, min(11*t/12 - 1, t/3, 1 - t/12))
    return max(0, min(t - 1 - d, 5*t/12 - d, 1 - d, 1 - t/12))


def knots(d):
    middle = [Q(12, 7), Q(12, 5)]
    if d == D0:
        return [Q(12, 11), *middle, Q(12)]
    return [1 + d, *middle, 12*d, Q(12)]


def check():
    triples = [(parameter(d), Q(s), Q(y)) for d,s,y in map(str.split, TABLE.splitlines())]
    assert len(R) == 8 and len(triples) == 20
    assert all(d == D0 or Q(".43") <= d <= Q(".45") for d in R)
    assert all(s > 0 and y >= 0 for _, s, y in triples)
    assert {d for d, _, _ in triples} == set(R)

    # Ten more copies of rows 18-20 at successively larger scales.
    for k in range(1, 11):
        for i in (17, 18, 19):
            d,s,y = triples[i]
            if i == 18:
                y = Q('0.686587587504')
            triples.append((d, s*Q('5.7516148132')**k, y))
    assert len(triples) == 50

    # On each interval between knots, H is affine.
    points = sorted({Q(0), Q(1)} | {k/s for d, s, _ in triples
                                    for k in knots(d) if k < s})
    values = [sum(y*profile(d, s*u) for d, s, y in triples) for u in points]
    area = Q(0)
    for a, b, x, z in zip(points, points[1:], values, values[1:]):
        lo, hi = sorted([x, z])
        if hi <= 1:
            area += (b-a)*(lo+hi)/2
        elif lo >= 1:
            area += b-a
        else:
            # The shortfall from the unit rectangle is a triangle.
            area += (b-a)*(1 - (1-lo)**2/(2*(hi-lo)))
    cost = sum(y * R[d] / s for d, s, y in triples)
    return area, cost


if __name__ == "__main__":
    area, cost = check()
    assert area > Q("0.817301032032028")
    assert cost < Q("0.480533333905061")
    assert area - cost > Q("0.336767698126967")
    for label, value in [("Integral", area), ("Cost", cost),
                         ("Lower bound", area-cost)]:
        print(f"{label:18s} {value * 10**15 // 1} / 10^15 (rounded down)")
