"""Verify the progression areas and test shifted windows at individual primes."""
from fractions import Fraction as Q
from math import gcd, isqrt
from check_large import add_grid, smith_counts

def profiles(y):
    a = max(0, Q(11, 12)-2*y)
    r = max(0, Q(17, 24)-y)
    u = max(0, 1-4*y)
    w = min(1, a+max(0, Q(1, 12)-2*y)+max(0, Q(7, 24)-y)+r)
    gain = max(0, 1-abs(y-Q(5, 8))-max(0, Q(7, 24)-y)-max(0, Q(17, 24)-3*y)-a)
    return w, 2*w-2*a-r+u, gain

def areas():
    cuts = sorted({Q(0), Q(1, 24), Q(1, 8), Q(11, 48), Q(1, 4), Q(7, 24),
                   Q(11, 24), Q(17, 24), Q(17, 72), Q(37, 168), Q(5, 8), Q(13, 8)})
    z = [Q(0)]*3
    for a, b in zip(cuts, cuts[1:]):
        v = profiles((a+b)/2)
        for i in range(3):
            assert 2*v[i] == profiles(a)[i]+profiles(b)[i]
            if i != 1 or a >= Q(1, 8):
                z[i] += (b-a)*v[i]
    assert z == [Q(51, 128), Q(107, 576), Q(577, 756)]
    assert z[0] < Q(115, 288) and z[1] > Q(53, 288) and z[2] > Q(2401, 3168)
    assert z[0]-(z[1]+z[2])/4 > Q(16, 100)
    print("cost, two-sign saving, threshold", *z)

def band(D, q):
    a, b, half = Q(5, 12), Q(5, 24), Q(1, 2)

    def small(y):
        return max(0, min((D+q)*y-b, half+2*y)-max(a, (D-2)*y-half)-1+D*y)

    def large(y):
        return 1-(Q(11, 12)-2*y)-max(0, Q(1, 12)-2*y)-(
            max(0, 3*y-Q(7, 24)) if q == -1 else 0)

    def integrate(f, lower, upper, cuts):
        z = sorted({lower, upper} | {y for y in cuts if lower < y < upper})
        ans = Q(0)
        for l, u in zip(z, z[1:]):
            assert f(l)+f(u) == 2*f((l+u)/2)
            assert min(f(l), f(u)) >= 0
            ans += (u-l)*(f(u)+f(l))/2
        return ans

    # Crossings for the min and max, then roots of their four differences.
    cuts = [Q(17, 24*(D+q-2)), Q(11, 12*(D-2)), Q(1, 4*(D-1)),
            Q(13, 8*(2*D+q)), Q(11, 12*(D+2)), Q(17, 24*(D+q+2))]
    return (integrate(small, Q(1, 2*D), Q(1, D), cuts),
            integrate(large, Q(1, D), Q(1, 8), [Q(1, 24), Q(7, 72)]))


def extended_areas():
    def saving(D):
        return Q(107, 576)+sum(sum(band(D, q)) for q in (1, -1))
    assert band(8, 1)[0] == Q(23, 4284) and band(8, -1)[0] == Q(1, 480)
    assert saving(8) == Q(22073, 114240)
    assert sum(band(10, q)[1] for q in (1, -1)) == Q(137, 9600)
    assert Q(107, 576)+Q(137, 9600) > saving(8)
    assert saving(14) == Q(77213, 354816)
    assert Q(51, 128)-(saving(8)+Q(577, 756))/4 > Q(159, 1000)
    print("extended two-sign savings at D=8 and D=14", saving(8), saving(14))


def window(p, D, u, b):
    sign = 1 if u >= 0 else -1
    start = (sign*(u-b)-1) % D+1
    total, marked = 0, False
    for j in range(start, abs(u), D):
        if j % p:
            total += p*D*pow(j, -1, p)
        else:
            total += D*pow(j//p, -1, p*p)
            marked = True
    return total, marked

def band_tests():
    # Exact label counts below p=m for both signs. Test every central sample.
    cases = sums = 0
    for D in range(8, 42, 2):
        for m in (24, 48, 72):
            for p in range(m//2+1, m):
                if gcd(p, D) != 1 or any(p % j == 0 for j in range(2, isqrt(p)+1)):
                    continue
                for q in (1, -1):
                    s = q*p % D
                    b, c = D//2, (D//2-s) % D
                    lo = max(D*(5*m//12), (D-2)*p-D*m//2)
                    hi = min((D+q)*p-D*(5*m//24), D*m//2+2*p)
                    labels = set()
                    for x in range(b, D*p, D):
                        if not lo < x < hi:
                            continue
                        assert x % p not in labels
                        labels.add(x % p)
                        for i in range(2, D, 2):
                            t = x-(q*i % D)*p
                            assert (t-b+s*i) % D == 0 and abs(t) < D*m//2
                            assert not window(p, D, t-D*(5*m//12), b)[1]
                            assert not window(p, D, t+D*(5*m//24), c)[1]
                    assert abs(len(labels)-max(0, Q(hi-lo, D))) <= 1
                    sums += max(0, len(labels)-(m-p))
                    cases += 1
    assert sums > 0
    print(f"repeated-residue tests {cases}    independent relations certified {sums}")


def test(p, D, m):
    # Maximal even grid set. Each adjusted window has its own C_i added,
    # so any weights summing to zero give the desired regular cancellation.
    s = p % D
    b, c = D//2, (D//2-s) % D
    h = [sum(pow(j, -1, p) for j in range(1, 1+p*i//D)) % p for i in range(D)]
    left = p*(D//2-1)+D*(5*m//24)
    right = p*b-D*(5*m//12)
    lo, hi = sorted((left, right))
    S = set(range(lo//D+1, (hi-1)//D+1))
    K = {}
    M = [[0]*m for _ in range(m)]
    for i in range(2, D, 2):
        nodes = {}
        for j in range(-m//2, m//2):
            t = j*D+(b-s*i) % D
            v, g = window(p, D, t-D*(5*m//12), b)
            w, k = window(p, D, t+D*(5*m//24), c)
            z = (v-w+p*(h[i]-h[i-1])) % (p*p)
            r = -t*pow(D, -1, p) % p
            if g or k:
                K.setdefault(r, []).append((i, g, k))
                if r in S:
                    assert g != k
                    d = b if g else D//2-1
                    assert (t+D*r) % p == 0
                    assert (z*((t+D*r)//p-d)+D) % p == 0
            else:
                assert r not in S
                F = sum(D*pow(t+D*l, -1, p) for l in S)
                assert (z-p*(F if right > left else -F)) % (p*p) == 0
            nodes[t] = z
        add_grid(M, nodes, p, 1 if i < D-2 else 2-D//2)
    assert all(len(K[k]) == 1 and K[k][0][0] == 2 for k in K.keys()-S)
    both = sum(any(g for _, g, _ in K[k]) and any(w for _, _, w in K[k])
               for k in K.keys() & S)
    minus, plus = smith_counts(M, p)
    assert minus <= len(K)
    assert plus >= m-len(S.union(K))-both
    return both

if __name__ == '__main__':
    areas()
    extended_areas()
    band_tests()
    m = 24
    count = mixed = 0
    for D in (8, 10, 12, 14, 16, 20, 24):
        for p in range(37*D*m//168+1, 13*D*m//8):
            if gcd(p, D) != 1 or any(p % j == 0 for j in range(2, isqrt(p)+1)):
                continue
            if p > D*m//3 and p % 17 not in (1, 2):
                continue
            mixed += test(p, D, m)
            count += 1
    assert mixed > 0
    print(f"shifted-window local tests {count}    mixed poles {mixed}")
