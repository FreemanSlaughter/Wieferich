"""Exact geometry and arithmetic for the unmodified prime example.

No large matrix is built. The theorem counts Smith levels from these data.
Small adjusted matrices test the rank calculation directly.
"""
from math import isqrt
from check_large import GRIDS, WEIGHTS, window, add_grid, smith_counts

def data(m, p):
    assert all(p % j for j in range(2, isqrt(p)+1))
    assert m % 2 == 0 and 7*m+56 < 2*p and p < 7*m-28
    s = p % 14
    z = [(7-s*i) % 14 for i in GRIDS]
    Z = [(7-i) % 14 for i in GRIDS]
    assert Z == [5, 11, 13]
    assert all((w-p*W) % 14 == 0 for w, W in zip(z, Z))
    b = [(w-p*W)//14-m//2 for w, W in zip(z, Z)]
    S = range(6*p//14+1, 7*p//14+1)
    k = sum(14*j+z[0] < -p for j in range(-m//2, m//2))
    K = range(-b[0]-k+1, -b[0]+1)
    assert K.start == S.start and K.stop <= S.stop
    d = len(S)-k
    assert m-k-1 > 2*d and m > d
    def distance(x, y):
        return min((x-y) % p, (y-x) % p)
    assert distance(b[0], b[1]) > m and distance(b[0], b[2]) > m
    assert distance(b[1], b[2]) > d
    # Directly locate every pole on every grid.
    for j, u in enumerate(b):
        on_grid = [r for r in S if (-r-u) % p < m]
        assert on_grid == (list(K) if j == 0 else [])
    return S, K, (k, d, m-len(S))

def exact_instance():
    p, m = 491531, 140000
    assert pow(7, p-1, p*p) == 1
    S, K, counts = data(m, p)
    assert S == range(210657, 245766) and K == range(210657, 245547)
    assert counts == (34890, 219, 104891)
    print(f"actual base-7 Wieferich prime {p}, m = {m}")
    print("Smith counts (negative, zero, positive including infinite)", counts)
    assert counts[2]-counts[0] == 70001

def finite_checks():
    total = 0
    for m in (24, 28, 32, 36, 40):
        for p in range(7*m//2+29, 7*m-28):
            if any(p % j == 0 for j in range(2, isqrt(p)+1)):
                continue
            _, _, counts = data(m, p)
            M = [[0]*m for _ in range(m)]
            for i, weight in zip(GRIDS, WEIGHTS):
                nodes = {}
                for j in range(-m//2, m//2):
                    u = 14*j+(7-p*i) % 14
                    first, _ = window(p, u, 7)
                    second, _ = window(p, u, 6*p % 14)
                    nodes[u] = (first-second) % (p*p)
                add_grid(M, nodes, p, weight)
            # Change only the regular scalar to force the model condition.
            q = (pow(7, p-1, p*p)-1)//p
            for j in range(m):
                M[j][j] = (M[j][j]-7*p*q) % (p*p)
            minus, plus = smith_counts(M, p)
            assert (minus, m-minus-plus, plus) == counts
            total += 1
    print("small adjusted matrices with all three counts exact", total)

if __name__ == '__main__':
    exact_instance()
    finite_checks()
