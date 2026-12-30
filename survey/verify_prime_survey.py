"""Independent checks on the finite survey, using only the Python standard library.

Freeman Slaughter, University of South Florida, fslaughter@usf.edu
Run python3 verify_prime_survey.py prime_survey.txt
"""
import math
from pathlib import Path
import sys


def prime_count(n):
    """Count primes by eliminating least prime factors on floor quotients."""
    root = math.isqrt(n)
    values = [n // d for d in range(1, root + 1)] + list(range(n // root - 1, 0, -1))
    count = {v: v - 1 for v in values}
    for p in range(2, root + 1):
        if count[p] == count[p - 1]:
            continue
        # Descending order keeps count[v//p] at its value before this prime.
        previous = count[p - 1]
        for v in values:
            if v < p * p:
                break
            count[v] -= count[v // p] - previous
    return count[n]


def small_hits(limit, bases):
    """Sieve the full small interval and use Python modular exponentiation."""
    sieve = bytearray([1]) * (limit + 1)
    sieve[:2] = bytes(2)
    for d in range(2, math.isqrt(limit) + 1):
        if sieve[d]:
            for m in range(d*d, limit+1, d):
                sieve[m] = 0
    hits = {a: [] for a in bases}
    for p in range(3, limit+1, 2):
        if sieve[p]:
            for a in bases:
                if pow(a, p-1, p*p) == 1:
                    hits[a].append(p)
    return hits


def check(filename, independent=None):
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    lines = Path(filename).read_text().splitlines()
    assert lines[0].split() == "X primes_interval pi W2_interval W2 W3_interval W3 W5_interval W5".split()
    rows = [list(map(int, row.split())) for row in lines[1:-3]]
    assert 1 <= len(rows) <= 31
    limit = 2**len(rows)
    hits = {}
    for base, row in zip([2, 3, 5], lines[-3:]):
        label, *values = row.split()
        assert label == f"base_{base}"
        hits[base] = list(map(int, values))
        assert hits[base] == sorted(set(hits[base]))
        for p in hits[base]:
            assert 2 < p <= limit and p % 2 == 1
            assert all(p % d for d in range(3, math.isqrt(p)+1, 2))
            assert pow(base, p-1, p*p) == 1
    previous = 0
    for k, row in enumerate(rows, 1):
        x = 2**k
        pi = prime_count(x)
        expected = [x, pi-previous, pi]
        for values in hits.values():
            expected.extend([sum(x//2 < p <= x for p in values), sum(p <= x for p in values)])
        assert row == expected, (row, expected)
        previous = pi
    cutoff = min(limit, 2**20)
    small = small_hits(cutoff, hits)
    for a, values in hits.items():
        assert small[a] == [p for p in values if p <= cutoff]
    if independent is not None:
        records = Path(independent).read_text().splitlines()
        assert limit == 2**31
        assert records[-1] == f"prime_count {previous}"
        pairs = [(a, p) for a in hits for p in hits[a]]
        assert sorted(tuple(map(int, line.split())) for line in records[:-1]) == pairs
        print(f"Independent full C++ search through {limit} agrees for each base.")
    print(f"Verified all {len(rows)} prime counts and table rows through {limit}.")
    print(f"Verified primality and the congruence for all {sum(map(len, hits.values()))} listed hits.")
    print(f"Independent exhaustive Python search through {cutoff} agrees for each base.")


if __name__ == "__main__":
    check(sys.argv[1] if len(sys.argv) > 1 else 'prime_survey.txt',
          sys.argv[2] if len(sys.argv) > 2 else None)
