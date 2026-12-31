"""Verify the 7-adic blocks and direct examples for the signed determinant."""
from fractions import Fraction as Q
from math import comb
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "compensation"))
from check_determinants import determinant, window, GRIDS, WEIGHTS

def val(x):
    def count(n):
        assert n
        result = 0
        while n % 7 == 0:
            result += 1
            n //= 7
        return result
    return count(x.numerator) - count(x.denominator)

def residue(x):
    return x.numerator*pow(x.denominator, -1, 7) % 7

def direct(m, s):
    # Interpolate on the original grids, using the monic falling factorial
    # basis centered at the first node of the last grid.
    z = [(7-s*i) % 14 for i in GRIDS]
    origin = z[-1]-7*m
    mat = [[0]*m for _ in range(m)]
    for a, w in zip(z, WEIGHTS):
        for k in range(m):
            u = 14*k+a-7*m
            g = w*(window(u, 7)-window(u, (7-s) % 14))
            # Cardinal polynomial in X-X_0. The jth basis element is
            # Y (Y-7) ... (Y-7(j-1)). Multiply successively by Y-b.
            col = [Q(1)]
            for n in range(m):
                if n == k:
                    continue
                b = Q(14*n+a-7*m-origin, 2)
                col = [((7*i-b)*c+d)/(7*(k-n))
                       for i,(c,d) in enumerate(zip(col+[0], [0]+col))]
            for j in range(m):
                for i,h in enumerate(col):
                    mat[i][j] += g*h
                g *= Q(u-origin, 2)-7*j
    return mat

def small_det(a):
    if not a:
        return 1
    return sum((-1)**j*x*small_det([r[:j]+r[j+1:] for r in a[1:]])
               for j,x in enumerate(a[0]))

def upper(e, s):
    def entry(i, j):
        v = Q(0)
        for w,d in [(-4, 3*s), (-2, -s)]:
            for a in range(j+1):
                for q in range(1, 2*e-a):
                    if a+q < i:
                        continue
                    v += (w*comb(j,a)*d**(j-a)*comb(a+q,i)*(-d)**(a+q-i)
                          *Q((-1)**(q-1),q)*(Q(1,(d-4*s)**q)-Q(1,d**q)))
        return residue(v)
    return [[entry(i,j) for j in range(e, 2*e)] for i in range(e)]

def check(h, e, s):
    k = 7**h
    n = e*k
    m = 2*n
    mat = direct(m, s)
    assert val(determinant(mat)) == -m*h-e*e*k*(k+(k-1)//6)
    alpha = Q(14-14*n+(7-8*s)%14-(7-s)%14, 14)
    d = [Q(1)]
    top = upper(e,s)
    for i in range(m-1):
        d.append(d[-1]*7*(alpha+i))
    for i in range(m):
        for j in range(m):
            x = k*mat[i][j]
            if i >= n:
                x *= d[i]/d[n]
            if j < n:
                x *= d[n]/d[j]
            z = residue(x)
            if i < n:
                assert z == (top[i//k][(j-n)//k] if j >= n and (i-j)%k == 0 else 0)
            if i >= n and j < n:
                a = (i-j)//k
                assert z == (residue(Q(-6*(-1)**(a-1),a)) if (i-j)%k == 0 else 0)

if __name__ == '__main__':
    for e in (1, 2, 3):
        b = upper(e, 1)
        assert residue(small_det(b)) == (4,6,5)[e-1]
        print('e =', e, '   upper block', b)
        for s in (1,3,5,9,11,13):
            assert residue(small_det(upper(e,s)))
            check(0, e, s)
        check(1, e, 1)
        print('Checked all six classes at m =', 2*e, 'and s = 1 at m =', 14*e)
