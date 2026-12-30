"""Finite consistency checks for The diagonal in Fermat quotient collisions.
Python 3.9+, standard library only. The log and theta checks use floats.
The group, combinatorial and exponent checks are exact.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import permutations, product
from math import cosh, erfc, exp, factorial, gcd, isclose, log, pi, sqrt
from verify_collision import factors, primes, quotient, norm2


def parameters():
    energy = F(32, 13)
    s = 1+energy/3
    c = 1/s-F(1, 2)
    gain = 2*c/(1+2*c)
    assert 3*(2-s)+1+energy == 4
    assert s == F(71, 39) and c == F(7, 142) and gain == F(7, 78)
    assert (1-gain)*F(2, 3) == F(71, 117)
    assert 1-2*c == F(64, 71)
    for i in range(1501):
        rho = F(i, 1500)
        g = min(2*rho/5, rho/(1+2*rho))
        for j in range(21):
            delta = rho*j/20
            lam = max(F(5, 2), 1+2*rho-delta)
            assert rho/lam-g <= F(4, 25)*delta
            if lam > F(5, 2):
                assert (4-lam+1+delta)/2 == 4-lam+rho-1
        if rho in (F(1, 2), F(3, 4)):
            b = F(9, 14) if rho == F(1, 2) else F(17, 22)
            assert 2*(1-b)*g == (2*b-1)*(1-rho)
            assert 5*(2*b-1)/(6*b-1) == rho
            if rho == F(3, 4):
                assert 2*rho**2 - (4*b-3)/(2*b-1)*rho == 1
    return 1501*21


def group_tests(p):
    m = p*p
    kernel = {pow(t, p, m) for t in range(1, p)}
    assert len(kernel) == p-1
    assert kernel == {x for x in range(1, m) if x % p and quotient(x, p) == 0}
    count = 0
    for d in range(1, p):
        if (p-1) % d:
            continue
        G = {x for x in kernel if pow(x, d, m) == 1}
        assert len(G) == d
        assert G == {x for x in kernel if pow(x, d, p) == 1}
        assert sum(x*x % m in G for x in range(1, m) if x % p) <= 2*d
        for T in (p//2, p-1):
            direct = Counter()
            primitive = Counter()
            for u in range(1, T+1):
                for v in range(1, T+1):
                    z = u*pow(v, -1, m) % m
                    if z in G:
                        direct[z] += 1
                        if gcd(u, v) == 1:
                            assert z not in primitive
                            primitive[z] += T//max(u, v)
            assert direct == primitive
            count += 1
    # The frequency-coset second moment equals a count of all equal pairs.
    classes = defaultdict(list)
    for u in range(1, p):
        classes[quotient(u, p)].append(u)
    for row in classes.values():
        q = row[0]
        assert all(a*pow(q, -1, m) % m in kernel for a in row)
    return count


def theta_test(p):
    # Complete the h-sum on the upper half-line. Check just the retained
    # finite Gaussian pairs, using their exact complementary-error integrals.
    pairs = []
    for u in range(1, p):
        for v in range(1, p):
            if gcd(u, v) == 1 and quotient(u, p) == quotient(v, p):
                a = sqrt(2/(u*u+v*v))
                k = max(u, v)
                integral = 2*a*sum(erfc(sqrt(pi*(u*u+v*v))*d/p)/d
                                   for d in range(1, (p-1)//k+1))
                assert integral+1e-10 >= 2*a*(log(p/k)-2*sqrt(2))
                pairs.append((k, a, integral))
    for h in range(1, p):
        count = norm2(Counter(quotient(n, p) for n in range(1, h+1)))
        weight = sum(a for k, a, _ in pairs if k <= h)
        retained = sum(z for k, _, z in pairs if k <= h)
        assert weight+1e-10 >= count/h
        assert retained+1e-10 >= 2*(log(p/h)-2*sqrt(2))*weight
    return p-1


def kernel_test():
    # Verify the displayed base-two value with rational bounds.
    # For 40 terms enclose each square root by bisection, then bound the tail.
    lo = hi = F(0)
    for j in range(1, 41):
        squared = F(2, 1 + 4**j)
        a, b = F(0), F(1)
        for _ in range(55):
            c = (a+b)/2
            if c*c <= squared:
                a = c
            else:
                b = c
        lo += 2*a
        hi += 2*b
    hi += F(3, 2**40)
    assert F(265488, 100000) < lo < hi < F(265489, 100000)
    # Check the dilation identity term by term before integrating in w,z.
    count = 0
    for u, v in ((1, 1), (1, 2), (3, 5), (27, 13), (11, 1)):
        for a, b in product(range(-8, 9), repeat=2):
            w, z = a/4, b/4
            gauss = exp((w+z)/2)*sqrt(2/(u*u*exp(2*w)+v*v*exp(2*z)))
            kernel = 1/sqrt(u*v*cosh(log(u/v)+w-z))
            assert isclose(gauss, kernel, rel_tol=1e-13)
            count += 1
    return count


def entropy(cnt):
    n = sum(cnt.values())
    return log(n)-sum(k*log(k) for k in cnt.values() if k)/n


def column_test(rows, k):
    # Enumerate input rows and permutations exactly. Compare entropies in nats.
    first, second = map(Counter, zip(*rows))
    joint = Counter(rows)
    info = entropy(first)+entropy(second)-entropy(joint)
    dx, out, outperm = Counter(), Counter(), Counter()
    trials, correct, marked = 0, 0, 0
    for sample in product(rows, repeat=k):
        earlier, labels = zip(*sample)
        for perm in permutations(range(k)):
            y = tuple(labels[j] for j in perm)
            dx[earlier] += 1
            out[earlier, y] += 1
            outperm[earlier, y, perm] += 1
            indices = [j for j, a in enumerate(earlier)
                       if len(rows)*joint[a, y[0]] >= k*k*first[a]*second[y[0]]]
            trials += 1
            marked += perm[0] in indices
            correct += indices == [perm[0]]
    assert k*correct >= k*marked-trials
    cond = entropy(joint)-entropy(first)
    delta = entropy(out)-entropy(dx)-k*cond
    assert -1e-9 <= delta <= k*info+1e-9
    assert isclose(entropy(outperm)-entropy(dx)-log(factorial(k)), k*cond,
                   abs_tol=1e-9)
    assert delta+1e-9 >= log(factorial(k))-k*log(2)-(k*(1-correct/trials))*log(k)
    return trials, marked


def frequencies():
    # Validate the potential drop for partitions of small set systems.
    tests = 0
    for p in primes(59)[1:]:
        rows = [set(factors(x)) for x in range(1, p*2) if x % p]
        for mod in (2, 3, 5):
            parts = defaultdict(list)
            for labels in rows:
                parts[len(labels), sum(labels) % mod].append(labels)

            def freq(block):
                return {x: F(n, len(block)) for x, n in
                        Counter(x for row in block for x in row).items()}

            def potential(dist):
                return -sum(q*log(q) for q in dist.values())

            before = freq(rows)
            drop, change = potential(before), 0.0
            for block in parts.values():
                after = freq(block)
                prob = len(block)/len(rows)
                drop -= prob*potential(after)
                terms = [q*log(q/before[x]) for x, q in after.items()]
                assert sum(max(0, -a) for a in terms) <= sum(before.values())/exp(1)+1e-9
                change += prob*sum(terms)
            assert drop >= -1e-9 and abs(drop-change) < 1e-9
            tests += 1
    return tests


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled.')
    print('Rational exponent and slope checks:', parameters())
    print('Subgroup and primitive counts:', sum(group_tests(p) for p in primes(59)[1:]))
    print('Theta and harmonic inequalities:', sum(theta_test(p) for p in primes(101)[1:]+[1093]))
    print('Gaussian dilation checks:', kernel_test(), 'and rational enclosure of Delta_2')
    examples = [[(i, i) for i in range(12)],
                [(i, (i+j) % 4) for i in range(4) for j in range(2)],
                [(0, 0)]*3+[(1, 0), (1, 1), (0, 2)]]
    trials, marked = map(sum, zip(*(column_test(a, k) for a in examples for k in (2, 3))))
    assert marked > 0
    print('Row and permutation trials:', trials, 'above likelihood threshold:', marked)
    print('Frequency partitions:', frequencies())
    print('All finite checks passed. Theta and entropy tests use floating-point logarithms or erfc.')
    print('These checks do not establish the asymptotic estimates.')
