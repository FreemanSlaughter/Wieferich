"""Finite checks of the harmonic shifts and large-prime estimates for base 5.

Python 3.9 or newer, standard library, assertions enabled.
"""
from collections import defaultdict
from fractions import Fraction as Q
from math import isqrt


def primes(bound):
    return [p for p in range(7, bound) if all(p % d for d in range(2, isqrt(p) + 1))]


def check(p):
    inv = [0] + [pow(i, -1, p) for i in range(1, p)]
    sums = [[0] for _ in range(2)]
    for i in range(1, p + 1):
        for j, A in enumerate(sums, 1):
            A.append((A[-1] + inv[i % p] ** j) % p)
    assert sums[0][-1] == sums[1][-1] == 0
    split = p % 5 in (1, 4)
    b = 1 if split else 2
    lo, hi = p // 6, b * p // 5
    h = lambda k: sums[0][(k % 30) * p // 30]
    a1, a2 = h(6), h(12)
    q = (pow(5, p - 1, p * p) - 1) // p
    assert (5 * q + 2 * (a1 + a2)) % p == 0
    C = {s: sum(h(6 * b + e * 3 * s) - h(5 + e * 3 * s)
                for e in (1, -1)) % p for s in (1, 3, 5, 7, 9)}
    j1, j3 = (-2 * a2, 5 * a1 - 8 * a2) if split else (5 * a2 - 8 * a1, -2 * a1)
    assert C[1] == C[9] == (C[5] + j1) % p
    assert C[3] == C[7] == (C[5] + j3) % p
    pinv = pow(p, -1, 10)
    assert (13 * (C[pinv] - C[5]) - 2 * (C[3 * pinv % 10] - C[5]) - 25 * q) % p == 0

    # Residue progressions in the boundary windows. Each term is processed once.
    accum = defaultdict(lambda: [0, 0, 0, 0])
    hits = defaultdict(list)
    data = {}
    checked = double = poles = exceptional = 0
    for u in range(1, 3 * p, 2):
        s = u * pinv % 10
        k = min(u % 10, (-u) % 10)
        values = [0, 0, 0, 0]
        terms = []
        for d, sign in ((5, 1), (6, -1)):
            for e in (1, -1):
                key = (u % 10, d, e)
                v = accum[key]
                # h/(10*d) with h congruent to u*d +/- 10 modulo 10*d.
                base = ((u * d + e * 10 - 1) % (10 * d)) + 1
                hnew = base + ((u * d - 1 - base) // (10 * d)) * (10 * d)
                if hnew > 0:
                    if hnew % p == 0:
                        hits[key].append((sign, Q(10 * d * p, hnew)))
                        off = 2
                        recip = 10 * d * inv[(hnew // p) % p]
                    else:
                        off = 0
                        recip = 10 * d * inv[hnew % p]
                    v[off] = (v[off] + sign * recip) % p
                    v[off + 1] = (v[off + 1] + sign * recip ** 2) % p
                for i in range(4):
                    values[i] = (values[i] + v[i]) % p
                terms.extend(hits[key])

        expected = []
        if s == 9 and 3 * u > 2 * p:
            expected.append((-1, Q(15)))
        if s == 3 and 3 * u > 4 * p:
            expected.append((-1, Q(15, 2)))
        if s == 1 and 3 * u > 8 * p:
            expected.append((-1, Q(15, 4)))
        if u > p and s in ((3, 9) if split else (5, 7)):
            expected.append((1, Q(10)))
        assert sorted(terms) == sorted(expected)
        g, g2, pg, p2g2 = values
        assert bool(terms) == bool(pg)
        if k == 5:
            assert bool(terms) == bool(p2g2)
        a = (u * pow(10, -1, p)) % p
        pole = lo < a <= hi or lo < (-a) % p <= hi
        if split:
            predicted = ((s == 9 and 2 * p < 3 * u < 3 * p)
                         or (s == 3 and 3 * p < 3 * u < 4 * p)
                         or (s == 1 and 8 * p < 3 * u < 9 * p))
            assert pole == predicted
            if pole:
                assert terms
                poles += 1
        if q == 0:
            assert (C[s] - C[5] - {1: 2, 3: 13, 5: 0}[k] * (a1 if split else a2)) % p == 0
            exceptional += 1

        if not terms and not pole:
            # Evaluate the two original shifted sums by direct integer prefixes.
            def window(t, j=0):
                return sums[j][(hi + t) % p] - sums[j][(lo + t) % p]
            assert (window(a) + window(-a) - C[s] - g) % p == 0
            checked += 1
            if k == 5:
                assert (window(a, 1) - window(-a, 1) - g2) % p == 0
                double += 1
        data[u] = (s, k, bool(terms), pole, g)

    # Check all collisions before imposing the cutoff u < 5m.
    buckets = defaultdict(list)
    edges = []
    for u, (s, k, mark, pole, g) in data.items():
        nodes = buckets[(k, u * u % p)]
        for v in nodes:
            sv, kv, mv, pv, gv = data[v]
            assert ((u + v == 2 * p and s == sv == 1)
                    or (u + v == 4 * p and s == sv == 7)
                    or (u - v == 2 * p and s == 1 and sv == 9))
            assert k != 5 and (u * u - v * v) % (p * p)
            assert mark == mv
            if not mark:
                assert not pole and not pv and g == gv
            edges.append((u, v))
        nodes.append(u)
        if split and s == 3 and p < u and 3 * u < 4 * p:
            v = 2 * p - u
            assert data[v][:4] == (9, 1, True, True)
            assert mark and pole and (u * u - v * v) % p == 0
            edges.append((u, v))

    # The proportionalities count independently if the graph is a forest.
    parent = {u: u for u in data}
    def root(u):
        while parent[u] != u:
            u = parent[u]
        return u
    for u, v in edges:
        a, b = root(u), root(v)
        assert a != b
        parent[a] = b
    return checked, double, poles, len(edges), exceptional


def profile(x):
    return max(Q(0), 1 - x / 30 - 3 * max(Q(0), 5 - x) / 10 - max(Q(0), 5 - 2 * x) / 10)


if __name__ == '__main__':
    knots = list(map(Q, [0, Q(15, 7), Q(5, 2), 5, 30]))
    area = sum((profile(a) + profile(b)) * (b - a) / 4 for a, b in zip(knots, knots[1:]))
    assert area == Q(655, 112)
    cases = primes(701) + [20771, 40487]
    totals = tuple(map(sum, zip(*(check(p) for p in cases))))
    assert totals[-1] > 0
    print(len(cases), 'primes checked')
    print('Shifts, derivatives, split poles, independent pairs, Wieferich nodes:', *totals)
    print('Weighted profile integral', area)
