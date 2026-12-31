#!/usr/bin/env python3
"""Direct finite check of the two Smith-level inequalities for m/2 < p < m.

The evaluation basis is 1,T,...,T^(p-1), W,TW,...,T^(m-p-1)W
with W=(T-T^p)/p. Adding C_i to each g_i models the regular
constant cancellation at a Wieferich prime, without assuming one.
"""
from math import isqrt
from check_large import GRIDS, WEIGHTS, smith_counts, window


def lattice(v, p, m):
    """Count half-integers x in (0,p), representing all lengths in units of 1/14."""
    assert v in (1, 5) and 14 < p < m < 2*p and m % 2 == 0
    offsets = [v*i % 14 for i in GRIDS]
    J = E = B = free = 0
    for x14 in range(7, 14*p, 14):
        nodes = [x14-a*p for a in offsets]
        triples = [[abs(t+14*d*p) < 7*m for t in nodes] for d in (-1, 0, 1)]
        left, central, right = triples
        assert all(1 <= sum(group) <= 2 for group in zip(*triples))
        if x14 > v*p:
            J += all(central)
            free += not (any(left) or any(right))
        else:
            assert x14 < v*p and not any(left)
            B += all(central) and all(right)
            E += not (all(central) or all(right))
    return J, E, B, free


def basis(u, p, m):
    """Values modulo p^2, with one extra digit of precision before dividing by p."""
    n = p*p
    t = u*pow(14, -1, n*p) % (n*p)
    w = (t-pow(t, p, n*p)) % (n*p)
    assert w % p == 0
    w //= p
    low = [1]
    for _ in range(1, p):
        low.append(low[-1]*t % n)
    return low+[w*a % n for a in low[:m-p]]


def middle_matrix(v, p, m):
    """Build the enlarged 3m by 3m system directly from the original windows."""
    n = p*p
    s = (v*p) % 14
    b, c = 7, (6*s) % 14
    h = [sum(pow(j, -1, p) for j in range(1, 1+p*i//14)) % p for i in range(14)]
    constants = [h[v*i % 14]-h[v*(i-1) % 14] for i in GRIDS]
    q7 = (pow(7, p-1, n)-1)//p
    assert (sum(w*c0 for w, c0 in zip(WEIGHTS, constants))+7*q7) % p == 0
    third = pow(3, -1, n)
    blocks = [(1, 0), (0, 1), (2*third, third)]
    matrix = []
    for i, const, (left, right) in zip(GRIDS, constants, blocks):
        z = (7-s*i) % 14
        for j in range(-m//2, m//2):
            u = 14*j+z
            a = basis(u, p, m)
            g1, _ = window(p, u, b)
            g2, _ = window(p, u, c)
            pg = (g1-g2+p*const) % n
            matrix.append([left*x % n for x in a] + [right*x % n for x in a]
                          + [pg*x % n for x in a])
    return matrix


def one_case(v, p, m):
    J, E, B, free = lattice(v, p, m)
    r = m-p
    upper = m-max(J+B-r, free)
    lower = max(0, J-r-E)
    units, plus = smith_counts(middle_matrix(v, p, m), p)
    minus = units-2*m
    assert 0 <= minus <= upper, (v, p, m, J, E, B, free, minus, upper)
    assert plus >= lower, (v, p, m, J, E, B, free, plus, lower)
    assert plus-minus >= J-r+free-m, (v, p, m, J, free, minus, plus)
    return upper-minus, plus-lower


def finite_middle_checks():
    for v in (1, 5):
        count = tight = 0
        slack = [0, 0]
        for p in (17, 19, 23, 29, 31):
            assert all(p % j for j in range(2, isqrt(p)+1))
            for m in range(p+1, 2*p, 2):
                gaps = one_case(v, p, m)
                count += 1
                tight += (gaps == (0, 0))
                for i in range(2):
                    slack[i] = max(slack[i], gaps[i])
        print(f"v = {v}     local tests {count}     both equalities {tight}"
              f"     largest gaps {tuple(slack)}", flush=True)


if __name__ == "__main__":
    finite_middle_checks()
