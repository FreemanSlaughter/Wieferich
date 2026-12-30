"""Finite checks for Weighted moments of Fermat quotient characters.
Run with Python 3.9+ and assertions enabled. Uses the standard library.
Only the kernel, Fejer and comparison-of-roots checks use floating point.
"""
from collections import Counter
from fractions import Fraction as F
from math import (cos, erfc, exp, gcd, hypot, isclose, lcm, log, pi, sin, sqrt)
from verify_collision import factors, primes, quotient

EULER = 0.5772156649015329


def slopes():
    B = F(4286, 2353)
    d = 2/B - 1
    E = d/(30*(1+d))
    assert E == (2-B)/60 and B == F(71, 39) + E/3
    assert 3*(2-B)+E+1+F(32, 13) == 4
    assert B < F(5977, 3276) and 2-B < F(1, 5)
    for j in range(5, 80):
        x = (d/j + F(1, j+1))/(1+d)
        assert F(1, j+1) <= x <= F(1, j)
        assert x - F(1, j+1) == d*(F(1, j)-x) <= E
    d0 = (sqrt(65)-5)/10
    f0 = (2+2*d0)/(6+5*d0)
    b0 = .5 + 1/((6+5*d0)**2+2)
    assert isclose(2*f0, 1-d0, rel_tol=1e-13)
    assert isclose(4*(1-b0)/(6+5*d0)**2, 2*b0-1, rel_tol=1e-13)
    assert b0 > (2/3)/(1+d0)
    for j in range(501, 667):
        s = F(j, 1000)
        assert F(1, 4)+F(3, 4)*(1-2*s) == 1-F(3, 2)*s
        assert -F(1, 2)+(1-2*s)/2 == -s
        assert F(3, 2)-2*s > 0
    print("Cutoffs and slopes verified. Pointwise threshold", B)


def psi(u):
    return max(F(1, 12), min(F(1, 4), u-F(1, 2)), u-1)


def rectangles():
    # The exponents are continuous piecewise linear. The largest b
    # for each a occurs at t=.752, since psi is nondecreasing.
    t = F(752, 1000)
    knots = (F(7, 12), F(3, 4), F(5, 4))
    trials = 0
    for lo, hi, h, bound in (
            (60, 350, 2, F(235, 1000)),
            (350, 380, 3, F(7, 36))):
        left, right = F(lo, 1000), F(hi, 1000)
        pts = {left, right}
        for k in knots:
            pts.update([k, k/2, t-k/h])
        for a in pts:
            if left <= a <= right:
                score = psi(2*a)+psi(h*(t-a))+(psi(a) if h == 3 else 0)
                assert score/h <= bound < F(248, 1000)
                trials += 1
    assert F(71, 100)+psi(F(71, 100)) == F(92, 100) < F(96, 100)
    print("Rectangle endpoints and breakpoints checked:", trials)


def selberg(z):
    def mobius(n):
        f = factors(n)
        return 0 if any(i > 1 for i in f.values()) else (-1)**len(f)

    def phi(n):
        res = n
        for q in factors(n):
            res = res//q*(q-1)
        return res

    arg = range(1, z+1)
    g = sum(F(mobius(i)**2, phi(i)) for i in arg)
    assert g >= sum(F(1, i) for i in arg)
    y = {i: F(mobius(i), phi(i))/g for i in arg}
    w = {d: d*sum(mobius(k)*y[d*k] for k in range(1, z//d+1)) for d in arg}
    assert w[1] == 1 and all(abs(w[d]) <= d for d in arg)
    for r in arg:
        assert sum(w[d]/d for d in range(r, z+1, r)) == y[r]
    assert sum(w[d]*w[e]/lcm(d, e) for d in arg for e in arg) == 1/g


def expansion(p):
    # Independent full and primitive sums for m,n <= 3p. The principal
    # contribution is subtracted from both sides via the same h-completion.
    N = 3*p
    q = {n: quotient(n, p) for n in range(1, N+1) if n % p}
    def kernel(m, n):
        r = hypot(m, n)
        return 2*sqrt(2)*erfc(sqrt(pi)*r/p)/r

    direct = reduced = 0.
    diagonal = 0.
    slopes = set()
    residue_count = 0
    for m in q:
        for n in q:
            if q[m] != q[n]:
                continue
            val = kernel(m, n)
            direct += val
            if m == n:
                diagonal += val
            if gcd(m, n) != 1:
                continue
            if max(m, n) < p:
                slopes.add(m*pow(n, -1, p*p) % (p*p))
                residue_count += 1
            reduced += sum(kernel(d*m, d*n) for d in range(1, N//max(m, n)+1)
                           if d % p)
    assert residue_count == len(slopes) <= p-1
    assert isclose(reduced, direct, rel_tol=1e-12)
    assert diagonal <= direct+1e-10
    if p <= 23:
        # Directly project the two Gaussian sums over nontrivial h.
        y = sqrt(pi)/p
        chars = [sum(exp(-(n*y)**2)*complex(cos(2*pi*h*q[n]/p),
                                             sin(2*pi*h*q[n]/p)) for n in q)
                 for h in range(p)]
        proj = sum(abs(v)**2 for v in chars[1:])/p
        full = sum(exp(-(m*m+n*n)*y*y) for m in q for n in q if q[m] == q[n])
        assert isclose(proj, full-abs(chars[0])**2/p, abs_tol=1e-10)
    return len(slopes)


def gaussian():
    C = (EULER-log(4*pi))/2
    for j in range(12):
        t = 2.**(-j)
        value = sum(erfc(sqrt(pi)*t*d)/d for d in range(1, int(6/t)+1))
        # By the derivative formula the difference is between 0 and t.
        delta = value+log(t)-C
        assert -1e-11 <= delta <= t+1e-11
    print("Gaussian weight expansion checked at 12 scales.")


def amplifiers(p):
    trials = 0
    for J in (1, 2, p//2, p-1):
        coeff = Counter((i-j) % p for i in range(J) for j in range(J))
        # Full h-sum in the non-W case selects the zero coefficient.
        assert F(p*coeff[0]-J*J, p*J) == 1-F(J, p)
        for h in range(p):
            x = 2*pi*h/p
            w = 1+sum((1-j/(J+1))*cos(j*x)/j for j in range(1, J+1))
            assert w >= 1-log(2)-1e-10
            trials += 1
    return trials


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Assertions must be enabled.")
    slopes()
    rectangles()
    for z in range(1, 41):
        selberg(z)
    print("Selberg weight identities checked at 40 integer cutoffs.")
    gaussian()
    sample = primes(101)[1:]
    print("Primitive slopes and Gaussian expansions:", sum(map(expansion, sample)),
          "slopes across", len(sample), "odd primes")
    print("Fejer and geometric weight evaluations:", sum(map(amplifiers, sample)))
    print("All finite checks passed. Numerical approximations are used for the")
    print("kernel, Fejer and root checks. These tests do not prove asymptotic bounds.")
