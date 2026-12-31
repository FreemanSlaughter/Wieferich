"""Exact finite checks for sixth.tex. Run with python3 verify_sixth.py.

Weights use representatives 0 <= j <= n//2. A paired weight is the
sum of the two individual lambda coefficients at j and -j when j != 0.
"""
from fractions import Fraction as Q
from functools import lru_cache
from math import gcd, lcm


def fold(j, n):
    return min(j % n, (-j) % n)


def multiplicity(j):
    return 2 if j else 1  # n is odd


def operator_row(j, n):
    """Terms in row j of T, allowing repeated indices."""
    for v in (j + 1, j - 1):
        yield fold(2 * v, n), 2
        yield fold(v, n), -1
    yield fold(3 * j, n), -3
    yield j, 1


def target(n, factors):
    """Paired coordinates of the functional sum v_ell(a) L_ell."""
    return [
        Q(multiplicity(j) * sum(e * (ell * (j % ell == 0) - 1)
                                for ell, e in factors.items()), n)
        for j in range(n // 2 + 1)
    ]


def solve_squarefree(n, factors, correction=None):
    """Solve T^t w = L with the redundant equation at 0 replaced by sum w = 0.

    For squarefree n coprime to 6, invertibility on all nonconstant even
    frequencies implies a pivot at every step, independently of L.
    """
    size = n // 2 + 1
    matrix = [[Q(0)] * size + [v] for v in target(n, factors)]
    for j, c in (correction or {}).items():
        matrix[fold(j, n)][-1] += c
    for j in range(size):
        for k, value in operator_row(j, n):
            matrix[k][j] += value
    matrix[0] = [Q(1)] * size + [Q(0)]
    for i in range(size):
        pivot = next((r for r in range(i, size) if matrix[r][i]), None)
        assert pivot is not None, (n, i)
        matrix[i], matrix[pivot] = matrix[pivot], matrix[i]
        row = matrix[i]
        matrix[i] = [x / row[i] for x in row]
        for r in range(size):
            if r != i and matrix[r][i]:
                factor = matrix[r][i]
                matrix[r] = [x - factor * y for x, y in zip(matrix[r], matrix[i])]
    return [row[-1] for row in matrix]


@lru_cache(None)
def prime_weights(ell):
    return solve_squarefree(ell, {ell: 1})


def weights(n, factors):
    """Construct w using only prime-order systems and averaging over fibres."""
    assert gcd(n, 6) == 1 and all(n % ell == 0 for ell in factors)
    result = [Q(0)] * (n // 2 + 1)
    for ell, e in factors.items():
        local = prime_weights(ell)
        for j in range(len(result)):
            k = fold(j, ell)
            result[j] += (Q(e * ell * multiplicity(j), n * multiplicity(k))
                          * local[k])
    assert sum(result) == 0
    product = [Q(0)] * len(result)
    for j, v in enumerate(result):
        for k, scalar in operator_row(j, n):
            product[k] += scalar * v
    assert product == target(n, factors)
    return result


def primes(limit):
    sieve = bytearray([1]) * (limit + 1)
    for p in range(2, limit + 1):
        if sieve[p]:
            yield p
            for m in range(p * p, limit + 1, p):
                sieve[m] = 0


def check_harmonic(n, factors, w, tables):
    """Compute C from H directly, without using T or distribution."""
    a = 1
    for ell, exponent in factors.items():
        a *= ell ** exponent
    den = lcm(*(v.denominator for v in w))
    coeff = [int(den * v) for v in w]
    m = 6 * n
    seen = set()
    count = 0
    for p, h in tables.items():
        if (den * m) % p == 0:
            continue
        inverse = pow(p, -1, m)

        def value(r):
            return h[((r * inverse) % m) * p // m]

        total = 0
        for j, v in enumerate(coeff):
            z = 3 * n + 6 * j
            total += v * (value(z + 6) + value(z - 6)
                          - value(z + n) - value(z - n))
        quotient = (pow(a, p - 1, p * p) - 1) // p
        assert (total - den * quotient) % p == 0, (n, a, p)
        seen.add(p % m)
        count += 1
    if n <= 35:
        assert seen == {r for r in range(m) if gcd(r, m) == 1}
    return count


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions to run these checks.")
    expected = {
        5: (25, [-11, -2, 13]),
        7: (49, [-26, -10, 32, 4]),
        11: (1089, [-681, -372, 662, -42, 464, -31]),
        35: (1225, [-544, -178, 662, 242, 32, 172, -178, -598, 32,
                    452, -248, 32, 662, 32, -808, -458, 452, 242]),
    }
    tables = {}
    for p in primes(1600):
        if p > 3:
            h = [0]
            for j in range(1, p):
                h.append((h[-1] + pow(j, -1, p)) % p)
            tables[p] = h

    cases = {
        5: {5: 1}, 7: {7: 1}, 11: {11: 1}, 13: {13: 1},
        25: {5: 4}, 35: {5: 2, 7: 3}, 49: {7: 1},
        65: {5: 1, 13: 2}, 77: {7: 3, 11: 1},
        143: {11: 1, 13: 1}, 175: {5: 3, 7: 2},
        385: {5: 1, 7: 2, 11: 3},
    }
    count = 0
    for n, factors in cases.items():
        w = weights(n, factors)
        if n in expected:
            den, nums = expected[n]
            assert [den * v for v in w] == nums, (n, w)
        if n <= 143 and all(n % (p * p) for p in primes(n)):
            assert solve_squarefree(n, factors) == w
        count += check_harmonic(n, factors, w, tables)
    print("Exact rational systems verified for", len(cases), "moduli.")
    print("Direct harmonic identities verified for", count, "modulus-prime pairs.")


if __name__ == "__main__":
    main()
