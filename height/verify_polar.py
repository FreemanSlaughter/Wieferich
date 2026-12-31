"""Check the ranks and profile integrals for Dm < p < 2Dm in local.tex."""

from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "progressions"))
from verify_general import factors, mod, reduce, system


def scaled_window(t, offset, D, p):
    """Evaluate p G(t/D,offset/D) mod p from its signed distances."""
    sign = 1 if t >= 0 else -1
    first = (sign * (t - offset) - 1) % D + 1
    value = 0
    for k in range(first, abs(t), D):
        if k % p == 0:
            assert k < p * p
            value += D * pow(k // p, -1, p)
    return value % p


def add_row(matrix, grid, u, scale, p):
    """Add a scaled evaluation at u times its Lagrange cardinal polynomial."""
    coeffs = [1]
    denominator = 1
    for v in grid:
        if v != u:
            denominator = denominator * (u - v) % p
            coeffs = [(x - v * y) % p
                      for x, y in zip([0] + coeffs, coeffs + [0])]
    scale = scale * pow(denominator, -1, p) % p
    evaluation = [pow(u, k, p) for k in range(len(grid))]
    for j, coeff in enumerate(coeffs):
        for k, value in enumerate(evaluation):
            matrix[j][k] = (matrix[j][k] + coeff * scale * value) % p


def check(a, d, s, m):
    D, b, c, weights = system(a, d, s)
    largest = max(factors(a))
    count = exact = improved = 0
    for p in range(D * m + 1, 2 * D * m):
        if any(p % j == 0 for j in range(2, isqrt(p) + 1)):
            continue
        if any(w.numerator % p == 0 or w.denominator % p == 0
               for w in weights.values()):
            continue
        matrix = [[0] * m for _ in range(m)]
        shift = 3 * D * m // 2
        for z, w in weights.items():
            grid = [D * j + z for j in range(-m // 2, m // 2)]
            for u in grid:
                coeff = (scaled_window(u - shift, b, D, p)
                         - scaled_window(u + shift, c, D, p))
                if coeff % p:
                    add_row(matrix, grid, u, mod(w, p) * coeff, p)
        i = p * pow(s, -1, D) % D
        k = 0
        if D // (2 * largest) < i <= D - D // (2 * largest):
            for j in range(-m // 2, m // 2):
                k += D * j + (b - s * i) % D < shift - p
                k += D * j + (b - s * (1 - i)) % D > p - shift
            assert abs(k - 2 * (2 * m - Q(p, D))) <= 2
        rank = reduce(matrix, m, p)
        basic = 2 * min(k, m) - k
        assert max(basic, k - m) <= rank <= min(k, m), (a, d, s, m, p)
        exact += int(k <= m)
        improved += int(k - m > basic)
        count += 1
    return count, exact, improved


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions to run these checks.")
    points = [Q(1), Q(5, 4), Q(3, 2), Q(2)]

    def area(profile):
        return sum((y - x) * (profile(x) + profile(y)) / 2
                   for x, y in zip(points, points[1:]))

    assert area(lambda x: max(1 - 2 * abs(x - Q(3, 2)), 3 - 2 * x)) == Q(5, 8)
    assert area(lambda x: min(1, 4 - 2 * x)) == Q(3, 4)
    count = exact = improved = 0
    for a, d, s in [(2, 4, 1), (2, 12, 5), (3, 6, 5), (5, 10, 1),
                    (7, 14, 3), (6, 12, 7), (11, 22, 13), (30, 60, 19),
                    (23, 46, 11), (35, 70, 3)]:
        for m in (4, 8, 12):
            n, e, h = check(a, d, s, m)
            count += n
            exact += e
            improved += h
    assert improved > 0
    print("Outer band rank bounds verified in", count, "cases.")
    print("Exact ranks for k <= m checked in", exact, "cases.")
    print("Intersection lower bound stronger in", improved, "cases.")
    print("Outer band integrals verified at 5/8 and 3/4.")


if __name__ == "__main__":
    main()
