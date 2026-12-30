"""Exact cost check for the matrix with unequal row and column cutoffs.

The analytic valuation inequalities and the real determinant estimate
are inputs. Python 3.9 or later is sufficient. Run without arguments.
"""
from fractions import Fraction as F
from math import lcm


def log_lower(x):
    """A rational lower bound for log(x), for rational x >= 1."""
    assert x >= 1
    e = 0
    while x >= 2:
        x /= 2
        e += 1

    def approx(t):
        z = (t - 1) / (t + 1)
        return sum(2 * z**i / i for i in range(1, 52, 2))

    return approx(x) + e * approx(F(2))


def directed(d=F(808, 9951), h=F(1, 25000)):
    """Calculate the cost using integer quadrature on every affine piece."""
    D = lcm(d.denominator, h.denominator)
    a, b = 1 + d, 1 - d
    A, B, H = (int(D * x) for x in (a, b, h))
    scale = 10**24

    def nodes(grid, cut):
        # A point (x, j) denotes t = x/(D*j). Distinct reduced x/j
        # differ by at least 1/M**2, so integer sort keys suffice.
        M = max(grid | {A + H, cut}) // cut + 1
        points = {(x, j) for x in grid for j in range(1, x // cut + 1)
                  if x < j * (A + H)}
        points |= {(A + H, 1), (cut, 1)}
        return iter(sorted(points, key=lambda z: z[0] * M * M // z[1],
                           reverse=True))

    def value(x, j):
        # This is 6*D*j times the reflected profile at x/(D*j).
        u, v = (abs((z * j + x) % (2 * x) - x) for z in (A, B))
        return sum(max(0, min(x, 3 * (u + r), 3 * (x - v - r)),
                       min(2 * x, 3 * (x - u - r), 3 * (v + r)))
                   for r in (-H * j, H * j))

    grid = {A, B}
    grid |= {k * (x + j * H) for x in (A, B) for k in (2, 3) for j in (-1, 1)}
    grid |= {A + i * B + j * H for i in (-1, 1) for j in (-2, 0, 2)}
    points = nodes(grid, H)
    x, j = next(points)
    u = value(x, j)
    reflected = 0
    for y, k in points:
        v = value(y, k)
        reflected += (scale * (x*k - y*j) * (u*k + v*j)
                      // (12 * D * D * j * j * k * k))
        x, j, u = y, k, v

    # Extra contributions at the first even cutoff and near multiples.
    grid = {z + i * H for z in (A, B) for i in (-3, -1, 0, 1, 3)}
    points = nodes(grid, 6 * H)
    x, j = next(points)
    extra = 0
    for y, k in points:
        z, ell = x*k + y*j, 2*j*k  # midpoint t = z/(D*ell)
        if z > (A - H) * ell:
            q = z - (A - H) * ell
        else:
            u, v = (abs((r * ell + z//2) % z - z//2) for r in (A, B))
            q = max(0, H * ell - min(u, v)) if max(u, v) > 3 * H * ell else 0
        extra += scale * (x*k - y*j) * q // (2 * D * D * j * k * ell)
        x, j = y, k

    height = 2*a*a + 5*b*b/4 + (a - b)*h + 21*h*h/4
    common = F(2, 35) - 2*d*d - 2*h*h
    saving = h*h * (F(3, 2) + log_lower((d - h) / ((1 + h) * h)))
    cost = (height - common - (a*a + h*h) * log_lower(F(2))
            - saving - F(reflected + extra, scale))
    print("Reflected sum", reflected)
    print("Extra sum", extra)
    print("Cost upper bound", 1 + cost * 10**14 // 1, "/ 10^14")
    if (d, h) == (F(808, 9951), F(1, 25000)):
        assert reflected == 180756018042360433343812
        assert extra == 13503698274723054
        assert cost < F("2.35823683720085")
    return cost


if __name__ == "__main__":
    directed()
    # Same combination as the shorter base-2 note. Only the d0 cost changes.
    import certificate as base
    base.R[base.D0] = F("2.35823683720085")
    area, cost = base.check()
    assert area-cost > F("0.336767698232289")
    assert cost < F("0.480533333799740")
    print("Combined lower bound", (area-cost)*10**15//1, "/ 10^15 (rounded down)")
    print("Adjusted cost", 1+cost*10**15//1, "/ 10^15 (rounded up)")
    print("Weighted upper bound", 1+base.R[base.D0]*385*10**15//1728, "/ 10^15 (rounded up)")
