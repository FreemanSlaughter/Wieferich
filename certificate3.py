"""Exact rational verification of the numerical argument for base 3."""
from fractions import Fraction as F

a, b = F(9, 5), F(6, 5)


def small(x):
    """Integrate the three prefix counts in the variable t/n."""
    def interval(cut):
        k = int(2*cut/x)
        return (k, (k+1)*x/2-cut) if k % 2 else (k, cut-k*x/2)
    ja, va = interval(a)
    jb, vb = interval(b)
    cuts = sorted([0, va, vb, x/2])
    total = F(0)
    for l, r in zip(cuts, cuts[1:]):
        m = (l+r)/2
        i = (ja + int((m < va) == (ja % 2 == 0))) % 6
        j = (jb + int((m < vb) == (jb % 2 == 0))) % 6
        d = [0, 1, 2, 2, 2, 1][j]
        if j in (2, 3, 4) and i != 3:
            d += 1
        if j in (0, 1, 5) and i != 0:
            d += 1
        total += d*(r-l)/3
    return total


def integral(limit):
    """Use exact midpoints between consecutive changes or crossings."""
    start = F(1, limit)
    cuts = {r/j for r in (2*a, 2*b, a+b, a-b)
            for j in range(1, int(r*limit)+1) if start <= r/j <= b}
    v = sorted(cuts | {start, b})
    return sum((r-l)*small((l+r)/2) for l, r in zip(v, v[1:]))


def trap(xs, ys):
    return sum((r-l)*(u+v)/2 for l,r,u,v in zip(xs, xs[1:], ys, ys[1:]))


xs = [F(k,10) for k in [15,24,30,36,48,120]]
C = trap(xs, [F(27,20), F(3,5), F(7,20), F(1,10), 0, 0])
N = trap(xs, [F(3,20), 0, F(1,10), 0, 0, 0])
I = trap(xs, [0, F(3,5), F(13,20), F(7,10), F(3,5), 0])
M = trap([b, F(3,2)], [F(2,5), F(4,5)])


def profile(t):
    return max(0, min(2*t/3-1, t/12+F(2, 5), 1-t/12))


def density():
    pts = [F(3, 5), F(24, 35), F(4, 5), F(9, 10), F(1)]
    g = [max(0, min(b-x, 2*x-b, x/2)-max(0, 2*x-a))/F(3) for x in pts]
    j = [max(0, min(x/4, 2*x-b, a-2*x))/F(3) for x in pts]
    extra = trap(pts, g)+2*trap(pts, j)
    assert extra == F(39, 700) and M == F(9, 50)
    assert (C, N, I) == (F(543,400), F(51,400), F(399,100))
    assert I == trap(xs, [profile(x) for x in xs])
    low = integral(2000)
    log2 = sum(F(2, (2*k+1)*3**(2*k+1)) for k in range(25))
    R = 3-M-low-extra+C-N-F(4,25)*log2
    assert low > F('0.3050519573') and R < F('3.57833021')
    R = F('3.57833021')
    terms = [(F('11.46638'), F('1.469564'))]
    terms += [(F('51.61389')*F('4.4885')**k, F('1.46345' if k == 0 else '1.46323'))
              for k in range(15)]
    points = sorted({F(0), F(1)} | {t/s for s, y in terms for t in xs if t < s})
    z = [sum(y*profile(s*x) for s,y in terms) for x in points]
    area = F(0)
    for l, r, u, v in zip(points, points[1:], z, z[1:]):
        u, v = sorted([u, v])
        avg = (u+v)/2 if v <= 1 else 1 if u >= 1 else 1-(1-u)**2/(2*(v-u))
        area += (r-l)*avg
    fee = R*sum(y/s for s,y in terms)
    for label, v in [('small',low), ('area',area), ('cost',fee),
                     ('lower density',area-fee), ('weighted lower',1-R/I)]:
        print(label, v*10**12//1, '/ 10^12 (rounded down)')
    assert area-fee > F('0.0653491') and 1-R/I > F('0.10317538')


if __name__ == '__main__':
    density()
