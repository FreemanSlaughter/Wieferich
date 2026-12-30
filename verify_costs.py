"""Recompute twelve costs by the method of Ogarko, arXiv:2612.36233v2, §8.4.

Uses integer grids and downward rounding for lower bounds. This checks the
numerical integrations. The analytic valuation estimates are inputs.
Requires Python 3.9 or later. Run in the same directory as certificate.py.
"""
from fractions import Fraction as Q
from heapq import merge
from math import lcm
from certificate import D0, R, profile, knots


def lower_integral(d):
    # alpha=A/D, beta=B/D. Use t=U/(D*j), y=1/t. Every grid y=k/r
    # corresponds to j a multiple of U/(D*r). Include both endpoints.
    D = d.denominator
    A, B = D+d.numerator, D-d.numerator
    divs = {2*A, 2*B, 3*A, 3*B, A+B, A-B}
    U = lcm(*divs)
    start = U//A
    end = U*(2**19)//D if d == D0 else 65536*U//A
    scale = 10**(24 if d == D0 else 20)
    steps = [U//r for r in divs]
    seq = [range(((start+s-1)//s)*s, end+1, s) for s in steps]

    def value(j):
        # This equals 3*D*j times C_d(t) in §8.1.
        even_a = abs((A*j+U) % (2*U) - U)
        even_b = abs((B*j+U) % (2*U) - U)
        return max(min(U, 3*even_a, 3*(U-even_b)),
                   min(2*U, 3*(U-even_a), 3*even_b))

    j, v = start, value(start)
    total = intervals = 0
    for k in merge(*seq, [end]):
        if k == j:
            continue
        w = value(k)
        total += (scale*U*(k-j)*(v*k+w*j))//(6*D*D*j*j*k*k)
        j, v = k, w
        intervals += 1
    if d == D0:
        assert intervals == 5327486 and total == 180749538996144423796957
    return Q(total, scale)


def costs(d):
    alpha, beta = 1+d, 1-d
    log2_lower = sum(Q(2, (2*k+1)*3**(2*k+1)) for k in range(25))
    if d == D0:
        height = (13+6*d+13*d*d)/4
        integral_g = Q(0)
        integral_n = Q(2,35)-2*d*d
    else:
        height = 2+Q(7,6)*alpha**2
        # G vanishes at 12/11. Its slope changes at 2*beta.
        g_peak = 11*beta/6-1
        g_end = 5*alpha/12-d
        integral_g = (2*beta-Q(12,11))*g_peak/2+(alpha-2*beta)*(g_peak+g_end)/2
        integral_n = (Q(7,24)*(Q(12,7)-alpha)**2
                      + (12*d-Q(12,5))*(d-alpha/6)/2)
    return height - alpha**2*log2_lower - integral_g - integral_n - lower_integral(d)


if __name__ == "__main__":
    rho = R[D0]*Q(385, 1728)
    for d in R:
        computed = costs(d)
        assert computed <= R[d]
        points = knots(d)
        area = sum((b-a)*(profile(d,a)+profile(d,b))/2
                   for a,b in zip(points, points[1:]))
        assert rho*area <= R[d]
        print(f"Verified d = {d}, upper bound {int(R[d]*10**11)} / 10^11", flush=True)
