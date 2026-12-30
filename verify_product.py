"""Check the product for disjoint shifts. Freeman Slaughter, University of South Florida, fslaughter@usf.edu."""
from fractions import Fraction as F
from itertools import combinations
from math import prod, factorial
from functools import lru_cache


@lru_cache(None)
def boundary(x):
    return sum(F(2, k) for k in range(1, 2*x, 2)) - sum(
        F(3, k) for k in range(1 + x % 2, 3*x, 2) if k % 3
    )


@lru_cache(None)
def diagonal(x):
    return (sum(F(2,k)**2 for k in range(1,2*x,2)) -
            sum(F(3,k)**2 for k in range(1+x%2,3*x,2) if k%3))/(2*x)


def direct(x, y):
    a = [[(boundary(i)-boundary(j))/(j*j-i*i) if i != j else diagonal(i) for j in y] for i in x]
    for k in range(len(a)-1):
        for i in range(k+1, len(a)):
            t = a[i][k] / a[k][k]
            for j in range(k+1, len(a)):
                a[i][j] -= t*a[k][j]
    return prod(row[i] for i, row in enumerate(a))


def pochhammer(a, k):
    return prod(a+j for j in range(k))


def vandermonde(x):
    return prod(F(j*j-i*i, 4) for i,j in combinations(x, 2))


@lru_cache(None)
def factor(r, n):
    a = (F(1,4), F(3,4), F(1,6), F(5,6), r)
    z = 2*r+1
    d = F(14)/(4*(4*z*z-1)*(9*z*z-4))
    return d**n * prod(
        F(factorial(j)) * prod(pochhammer(u+v,j) for u,v in combinations(a,2))
        / prod(pochhammer(sum(a)-u,n-1+j) for u in a)
        for j in range(n)
    )


if __name__ == '__main__':
    checks = 0
    for r in (F(1), F(1,2)):
        for n in (1,2,3,4,5,6,9,12,16,20):
            nodes = tuple(int(2*r + 2*k) for k in range(2*n))
            subsets = combinations(nodes,n) if n <= 6 else (nodes[:n],nodes[::2])
            for x in subsets:
                y = tuple(j for j in nodes if j not in x)
                assert direct(x,y) == factor(r,n)*vandermonde(x)*vandermonde(y)
                checks += 1
    for n in (1,2,3,4,5,6,7,8,10,12,16,20):
        for j in range(2*n):
            r = F(1-j,2)
            nodes = tuple(abs(int(2*r + 2*k)) for k in range(2*n))
            x = tuple(sorted(nodes[:n]))
            if len(set(x)) != n:
                x = tuple(sorted(set(nodes))[:n])
            y = list(nodes)
            for i in x:
                y.remove(i)
            y.sort()
            assert len(set(y)) == n
            assert direct(x,y) == factor(r,n)*vandermonde(x)*vandermonde(y)
            checks += 1
    print(f'Passed {checks} exact comparisons.')

def rank_mod_p(x, p):
    a = [[(boundary(i)-boundary(j))/(j*j-i*i) if i != j else diagonal(i)
          for j in x] for i in x]
    scale = [p if 2*i>p else 1 for i in x]
    a = [[f * u * v for f,v in zip(row,scale)] for row,u in zip(a,scale)]
    a = [[f.numerator * pow(f.denominator,-1,p) % p for f in row] for row in a]
    rank = 0
    for k in range(len(x)):
        pivot = next((i for i in range(rank,len(x)) if a[i][k]),None)
        if pivot is None:
            continue
        a[pivot],a[rank] = a[rank],a[pivot]
        inv = pow(a[rank][k],-1,p)
        for i in range(rank+1,len(x)):
            t = a[i][k]*inv % p
            for j in range(k,len(x)):
                a[i][j] = (a[i][j] - t*a[rank][j]) % p
        rank += 1
    return rank


if __name__ == '__main__':
    checks = 0
    for n in range(1, 23):
        x = tuple(range(1, 2*n, 2))
        det = direct(x, x)
        for p in range(3*n+1, 14*n):
            if any(p%q == 0 for q in range(2,int(p**0.5)+1)):
                continue
            scaled = det * p**(2*max(0,n-(p+1)//4))
            q = scaled.numerator
            v = 0
            while q%p == 0:
                q //= p
                v += 1
            assert scaled.denominator%p and v == max(0,n-p//4+p//6)
            assert rank_mod_p(x,p) == n-v
            checks += 1
    print(f'Passed {checks} odd-block valuation and rank checks.')
