"""Exact area calculations and a rational enclosure for log(7)."""
from fractions import Fraction as Q
from pathlib import Path
import sys
from check_jets import verify
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "compensation"))
from check_middle import profile, intervals


def area(v):
    def extra(x):
        if v == 3:
            return 0
        J, E, B, I = intervals(v, 1/x)
        N, P = profile(v, x)
        return max(0, x*(1+J+B+I)-1-N-P)

    cuts = [Q(14, j) for j in range(28, 13, -1)]
    gain = 0
    for l, u in zip(cuts, cuts[1:]):
        assert extra(l)+extra(u) == 2*extra((l+u)/2)
        gain += (u-l)*(extra(l)+extra(u))/2
    return gain


def log7(n=56):
    x = Q(3, 4)
    lower = sum(2*x**j/j for j in range(1, 2*n, 2))
    return lower, lower+2*x**(2*n+1)/((2*n+1)*(1-x*x))


if __name__ == '__main__':
    delta = verify()
    assert delta == Q(13, 1080)
    gain = [area(v) for v in (1, 3, 5)]
    assert gain == [0, 0, 3*Q(245, 94392)]
    inc = sum(gain)/3
    cost = Q(25581671, 11737440)-delta
    avail = Q(429079, 193752)-delta+inc
    N = Q(1650917, 16432416)
    P = Q(17051, 208656)+inc
    lo, hi = (cost+7*z/24 for z in log7())
    assert Q(52987636, 10**8) < lo-avail < hi-avail < Q(52987638, 10**8)
    residual = lo-avail-(N-P)-Q(2, 13)
    print('mean correction above m', delta)
    print('mean added gain below m', inc)
    print('cost', cost, '+ (7/24) log(7) =', float(lo))
    print('available gain', avail, '=', float(avail))
    print('gap', float(lo-avail))
    print('optimistic residual', float(residual))
    assert residual > Q(35, 100)
