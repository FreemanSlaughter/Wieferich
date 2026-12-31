#!/usr/bin/env python3
"""Rational rank certificate for first-level losses in the three-grid system.

No large primes are sampled. For fixed k, each local matrix and each stack
in the finite rank tests is rational and has the same rank modulo every
sufficiently large prime. The endpoint lengths are rational as well.
"""
from fractions import Fraction as Q
from functools import lru_cache
from math import floor, gcd

INDICES = (2, 10, 8)
P_ROWS = ((3, 0), (0, 3), (2, 1))


def harmonic(n, a):
    """Oriented sum with terminal integer n and shift -a, where 0<a<1."""
    assert 0 < a < 1
    if n >= 0:
        return sum((1/(j-a) for j in range(1, n+1)), Q(0))
    return -sum((1/(j-a) for j in range(n+1, 1)), Q(0))


def local_row(v, k, j, n, left):
    a, h = Q(v*INDICES[j] % 14, 14), Q(v, 14)
    g = harmonic(n, a)-harmonic(n-left+(a < h), (a-h) % 1)
    # Scale the two P columns by 3, degree-d columns by 14^d and each
    # row by the denominator of g. All these are rational rank operations.
    y = 14*n-int(14*a)
    x1, x2 = P_ROWS[j]
    triple = (x1*g.denominator, x2*g.denominator, g.numerator)
    return tuple(c*y**d for d in range(k+1) for c in triple)


def primitive(row):
    g = gcd(*row)
    if g == 0:
        return tuple(row)
    if next(x for x in row if x) < 0:
        g = -g
    return tuple(x//g for x in row)


def basis(rows):
    """An echelon basis for the rational row space, using integer operations."""
    pivots = {}
    for row in rows:
        row = primitive(row)
        while any(row):
            j = next(i for i, x in enumerate(row) if x)
            if j not in pivots:
                pivots[j] = row
                break
            u = pivots[j]
            row = primitive([a*u[j]-b*row[j] for a, b in zip(row, u)])
    return tuple(pivots[j] for j in sorted(pivots))


def orthogonal(rows):
    if not rows:
        return ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    if len(rows) == 3:
        return ()
    if len(rows) == 2:
        (a, b, c), (x, y, z) = rows
        return (primitive((b*z-c*y, c*x-a*z, a*y-b*x)),)
    v, = rows
    j = next(i for i, x in enumerate(v) if x)
    return tuple(primitive([v[j]*(t == i)-v[i]*(t == j) for t in range(3)])
                 for i in range(3) if i != j)


@lru_cache(maxsize=None)
def local(v, k, left, samples):
    rows = [local_row(v, k, j, n, left) for j, n in samples]
    reduced = basis(rows)
    assert k == 0 or len(reduced) == len(rows), (v, k, left, samples)
    projected = tuple(row[-3:] for row in reduced if not any(row[:-3]))
    low_rank = len(reduced)-len(projected)
    assert low_rank == 3*k or (k == 1 and v != 3 and low_rank == 2)
    return 3*k-low_rank, projected


def pieces(v, k, t):
    h = Q(v, 14)
    shifts = [Q(v*i % 14, 14) for i in INDICES]
    cuts = {Q(0), Q(1), h}
    for a in shifts:
        cuts.update(((a-t/2) % 1, (a+t/2) % 1))
    cuts = sorted(cuts)
    for l, u in zip(cuts, cuts[1:]):
        x = (l+u)/2
        samples = []
        for j, a in enumerate(shifts):
            start = 1+floor(a-x-t/2)
            stop = 1+floor(a-x+t/2)
            assert stop-start in (k, k+1)
            samples.extend((j, n) for n in range(start, stop))
        loss, forms = local(v, k, x < h, tuple(samples))
        yield u-l, loss, forms


def heaviest(stacks):
    """Largest sum of lengths for a subset whose stacked rank is <3."""
    partial = [(Q(0), ())]
    for length, forms in stacks:
        extra = []
        for weight, rows in partial:
            joined = basis(rows+forms)
            if len(joined) < 3:
                extra.append((weight+length, joined))
        partial += extra
    return max(weight for weight, rows in partial)


def certificate(v, k, t):
    parts = list(pieces(v, k, t))
    assert len(parts) <= 8
    assert sum(l for l, _, _ in parts) == 1
    a = sum(l*loss for l, loss, _ in parts)
    D = sum(l*len(forms) for l, _, forms in parts)
    assert k == 0 or D == 3*(t-k)+a
    U = heaviest((l, forms) for l, _, forms in parts)
    V = heaviest((l, orthogonal(forms)) for l, _, forms in parts)
    return a+max(0, t-k-1+U, 2*(t-k)-D+V, 3*(t-k)-D)


def middle(v, t):
    if v == 3:
        return 0
    h = Q(v, 14)
    shifts = [Q(v*i % 14, 14) for i in INDICES]
    l, u = min(shifts), max(shifts)
    j = max(0, min(1, l+t/2)-max(h, u-t/2))
    left = min(h, max(0, l+t/2-1))
    right = max(0, min(h, u-t/2))
    b = max(0, left-right)
    free = max(0, min(1, 1+l-t/2)-max(h, u-1+t/2))
    return max(free, 1+j+b-t)


def verify(last=12):
    for k in range(1, last+1):
        for v in (1, 3, 5):
            values = []
            for j in range(15):
                t = k+Q(j, 14)
                ans = certificate(v, k, t)
                expected = middle(v, t) if k == 1 else 0
                assert ans == expected, (k, v, t, ans, expected)
                values.append(ans)
            if k == 1:
                for j in range(14):
                    # On each segment middle() is a maximum of affine
                    # functions. Equality at a midpoint proves linearity.
                    assert 2*middle(v, 1+Q(2*j+1, 28)) == values[j]+values[j+1]
                print(f"v={v}, k=1, lengths multiplied by 28:",
                      " ".join(str(28*x) for x in values))
    print(f"all v, 2 <= k <= {last}: zero limiting nullity ratio")
    print(f"checked {local.cache_info().misses} distinct local matrices")


if __name__ == "__main__":
    verify()
