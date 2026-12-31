"""Exact intermediate-prime profiles and the base-seven comparison."""
from fractions import Fraction as Q
from math import log
from check_large import GRIDS

def intervals(v, t):
    """Lengths in units of p.  t=m/p, with 1 <= t <= 2."""
    h = Q(v, 14)
    a = [Q((v*i) % 14, 14) for i in GRIDS]
    l, u = min(a), max(a)
    J = max(0, min(1, l+t/2)-max(h, u-t/2))
    left = min(h, max(0, l+t/2-1))
    right = max(0, min(h, u-t/2))
    E = max(0, right-left)
    B = max(0, left-right)
    free = max(0, min(1, 1+l-t/2)-max(h, u-1+t/2))
    return J, E, B, free

def profile(v, x):
    if v == 3:
        return 0, 0
    J, E, B, free = intervals(v, 1/x)
    n = max(0, x*free, x*(1+J+B)-1)
    return n, max(0, x*(1+J-E)-1, x*(1+J+free)-1-n)

def areas():
    tot = [Q(0), Q(0)]
    for v in (1, 3, 5):
        lifts = [Q(0), Q(0)]
        cuts = [Q(14, j) for j in range(28, 13, -1)]
        for a, b in zip(cuts, cuts[1:]):
            L, R = profile(v, a), profile(v, b)
            H = profile(v, (a+b)/2)
            for j in range(2):
                assert 2*H[j] == L[j]+R[j], (v, j, a, b, L, H, R)
                lifts[j] += (b-a)*H[j]
        for j in range(2):
            tot[j] += lifts[j]/3
        print(f"v = {v}     cost saved {lifts[0]}     extra gain {lifts[1]}")
    print(f"means     cost saved {tot[0]}     extra gain {tot[1]}    total {sum(tot)}")
    return tot

if __name__ == '__main__':
    saved, extra = areas()
    assert (saved, extra) == (Q(1650917, 16432416), Q(17051, 208656))
    cost = 1-saved+Q(6451, 5040)
    gain = extra+Q(27949, 13104)
    assert cost == Q(25581671, 11737440) and gain == Q(429079, 193752)
    c7 = 7*log(7)/24
    print(f"cost {cost+c7:.10f}    gain {float(gain):.10f}    gap {cost+c7-gain:.10f}")
    print(f"remaining-prime threshold {gain-Q(6451,5040)-c7:.10f}")
