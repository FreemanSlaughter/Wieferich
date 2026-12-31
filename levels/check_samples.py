"""Independent finite checks of the common regular part and the new pairing.

The pairing check subtracts the weighted constant from the regular term
to model the Wieferich assumption. The regular-part check uses raw windows.
"""
from pathlib import Path
from fractions import Fraction as Q
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "compensation"))
from check_large import GRIDS, WEIGHTS, window
from check_obstruction import harmonic


def reduce(a, mod):
    return a.numerator*pow(a.denominator, -1, mod) % mod


def samples(p, m, v):
    s = p*v % 14
    h = Q(v, 14)
    H = [sum(pow(j, -1, p) for j in range(1, 1+p*k//14)) for k in range(14)]
    poles = [Q(j, 2) for j in range(1, 2*p, 2) if 7*j < p*v]
    C = {i: (H[v*i % 14]-H[v*(i-1) % 14]) % p for i in GRIDS}
    q = (pow(7, p-1, p*p)-1)//p
    assert (sum(w*C[i] for i, w in zip(GRIDS, WEIGHTS))+7*q) % p == 0
    rows = {}
    for i in GRIDS:
        a = Q(v*i % 14, 14)
        for j in range(-m//2, m//2):
            u = 14*j+(7-s*i) % 14
            t = Q(u, 14)
            x = (t+p*a) % p
            n = (t-x)/p+a
            assert x.denominator == 2 and n.denominator == 1
            n = int(n)
            A = harmonic(n, a)-harmonic(n-(x < p*h)+(a < h), (a-h) % 1)
            f = sum(pow(int(x-z), -1, p) for z in poles if z != x)
            g = window(p, u, 7)[0]-window(p, u, (7-s) % 14)[0]
            assert (g-reduce(A, p*p)-p*(f-C[i])) % (p*p) == 0
            rows.setdefault(x, {})[i, n] = (t, g)
    return rows, C


def pair(p, m):
    rows, C = samples(p, m, 5)
    h = Q(5, 14)
    d = {i: -Q(5*i % 14, 14) for i in GRIDS}
    J, B, I = [], [], []
    for x, nodes in rows.items():
        central = all((i, 0) in nodes for i in GRIDS)
        if x > p*h:
            if central:
                J.append(x)
            if all(n == 0 for i, n in nodes):
                I.append(x)
        elif central and all((i, 1) in nodes for i in GRIDS):
            B.append(x)
    assert B and I and len(J)+len(B) > m-p
    for x in J+B:
        for z in I:
            value = 0
            for i, w in zip(GRIDS, WEIGHTS):
                def U(n):
                    t, g = rows[x][i, n]
                    # U_z(T) = 1-(T-z)^(p-1), supported on z modulo p.
                    return (g+p*C[i])*(1-pow(reduce(t-z, p*p), p-1, p*p))
                if x in J:
                    value += w*U(0)
                else:
                    value += w*((d[i]+1)*U(1)-(d[i]+h)*U(0))
            assert not reduce(value, p*p)
    return len(B)*len(I), len(J)*len(I)


if __name__ == "__main__":
    count = 0
    for p in (23, 29, 31, 37, 41, 43, 47, 53, 59, 61):
        for v in (1, 3, 5):
            for m in (6, p//2*2, 2*(p//3), 2*(p-1)):
                rows, _ = samples(p, m, v)
                count += sum(map(len, rows.values()))
    print('Raw sample congruences checked:', count)
    cases = [pair(p, 2*round(3*p/4)) for p in (43, 71, 113, 137)]
    print('Model pairings on two triples and central triples:', *map(sum, zip(*cases)))
