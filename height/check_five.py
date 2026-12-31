"""Check the transfer to the complementary pair of classes in five.tex.

Run with python3 check_five.py. The unchanged numerical comparisons
are checked separately by ../certificate5.py.
"""
from fractions import Fraction as Q
from math import isqrt


def label(u):
    return {1: 13, 3: 2, 5: 0}[min(u % 10, -u % 10)]


def distances(u):
    """Signed distances as numerators over 30, from the new windows."""
    for residue, sign in ((12, 1), (-12, 1), (5, -1), (-5, -1)):
        for h in range((3 * u + residue) % 30, 3 * u, 30):
            assert h > 0
            yield h, sign


def check_recurrence():
    def value(u):
        return sum(sign * Q(30, h) for h, sign in distances(abs(u)))

    assert value(3) == Q(-15, 2)
    for u in range(-301, 302, 2):
        delta = (Q(10, u+4) + Q(10, u+6)
                 - Q(30, 3*u+5) - Q(30, 3*u+25))
        assert value(u+10) - value(u) == delta


def check_reflections():
    """Compare complete principal-part lists with the old residue label."""
    cases = 0
    for p in (101, 103, 107, 109):
        tau = p * pow(7, -1, 10) % 10
        inv = pow(tau, -1, 10)
        for t in range(1, p, 2):
            for j in range(-10, 11):
                u = abs(t + 2*j*p)
                s = u * pow(p, -1, 10) % 10
                old = min(s*tau % 10, -s*tau % 10)
                assert label(u) == {1: 2, 3: 13, 5: 0}[old]
                actual = [(sign, h//p) for h, sign in distances(u) if h % p == 0]
                upper = [(1, 3*h) for h in range(1, 1+u//p)
                         if (h-s) % 10 in (2*inv % 10, -2*inv % 10)]
                lower = [(-1, h) for h in range(1, 1+3*u//p)
                         if h % 3 and (h-3*s) % 10 == 5]
                assert sorted(actual) == sorted(upper + lower)
                cases += 1
    return cases


def check_prime(p):
    inverse = [0] + [pow(h, -1, p) for h in range(1, p)]
    prefix, squares = [0], [0]
    for a in inverse[1:] + [0]:
        prefix.append((prefix[-1] + a) % p)
        squares.append((squares[-1] + a*a) % p)

    def harmonic(k):
        return prefix[(k % 30)*p//30]

    target = p % 5 in (2, 3)
    b = 1 if target else 2
    left, right = p//6, b*p//5
    inv = pow(p, -1, 10)
    constants = {}
    for s in range(1, 10, 2):
        constants[s] = sum(harmonic(6*b + e*3*s) - harmonic(5 + e*3*s)
                           for e in (-1, 1)) % p
    q = (pow(5, p-1, p*p)-1)//p
    assert (13*constants[3*inv % 10] - 2*constants[inv]
            - 11*constants[5] - 25*q) % p == 0

    # Maintain the running sums in each of the five physical progressions.
    state = {r: [0, 0, 0, 0] for r in range(1, 10, 2)}
    regular = {}
    values = derivatives = poles = pairs = 0
    for u in range(1, 4*p, 2):
        s = u*inv % 10
        row = state[u % 10]
        for offset, sign in ((12, 1), (18, 1), (5, -1), (25, -1)):
            h = 3*u - offset
            if h <= 0:
                continue
            k = 0
            if h % p == 0:
                h //= p
                assert h % p
                k = 2
            reciprocal = 30*inverse[h % p] % p
            row[k] = (row[k] + sign*reciprocal) % p
            row[k+1] = (row[k+1] + sign*reciprocal**2) % p
        g1, g2, pg, p2g = row
        key = (label(u), u*u % p)
        if key in regular:
            assert regular[key] == g1
            pairs += 1
        regular[key] = g1
        if u >= 3*p:
            continue

        expected = []
        if s == 9 and 3*u > 2*p:
            expected.append((-1, 15))
        if s == 3 and 3*u > 4*p:
            expected.append((-1, 15*inverse[2]))
        if s == 1 and 3*u > 8*p:
            expected.append((-1, 15*inverse[4]))
        if u > p and s in ((3, 9) if target else (5, 7)):
            expected.append((1, 10))
        assert pg == sum(sign*r for sign, r in expected) % p
        assert p2g == sum(sign*r*r for sign, r in expected) % p
        a = u * pow(10, -1, p) % p
        pole = left < a <= right or left < (-a) % p <= right
        if target:
            assert pole == ((s == 9 and 2*p < 3*u < 3*p)
                            or (s == 3 and 3*p < 3*u < 4*p)
                            or (s == 1 and 8*p < 3*u < 9*p))
            if pole:
                assert expected
                poles += 1
        if q == 0:
            assert (constants[s] - constants[5]
                    - label(u)*harmonic(6*b)) % p == 0
        if not expected and not pole:
            def shift(table, a):
                return table[(right+a) % p] - table[(left+a) % p]
            assert (shift(prefix, a) + shift(prefix, -a)
                    - constants[s] - g1) % p == 0
            values += 1
            if u % 5 == 0:
                assert (shift(squares, a) - shift(squares, -a) - g2) % p == 0
                derivatives += 1
    return values, derivatives, poles, pairs, int(q == 0 and target)


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    check_recurrence()
    print("Principal-part lists compared for", check_reflections(), "nodes.")
    primes = [p for p in range(13, 701)
              if all(p % j for j in range(2, isqrt(p)+1))] + [20771, 40487]
    counts = tuple(map(sum, zip(*(check_prime(p) for p in primes))))
    assert all(counts)
    print("Base-five transfer verified at", len(primes), "primes.")
    print("Shifts, derivatives, target poles, regularized pairs, "
          "target Wieferich primes", *counts)


if __name__ == "__main__":
    main()
