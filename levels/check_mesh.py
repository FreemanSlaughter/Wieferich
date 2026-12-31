"""Check the small moment tables and sample the transfer identities exactly."""
from fractions import Fraction as F
from math import comb, factorial, prod

def val(q):
    if not q:
        return 1000000
    def v(n):
        return 0 if n % 7 else 1+v(n//7)
    return v(q.numerator)-v(q.denominator)

def check_moments():
    polys = {
        1: [(1,), (5,1), (5,2,1), (1,6,0,1)],
        4: [(1,), (2,1), (5,5,1), (6,6,0,1)],
    }
    wanted = {1: (1,6,1,5), 4: (1,2,4,2)}
    def det(a):
        return sum((-1)**j*x*det([r[:j]+r[j+1:] for r in a[1:]])
                   for j,x in enumerate(a[0])) % 7 if a else 1
    for t in (1,4):
        for d in range(4):
            a = [[(t-2*(-1)**(i+j))*pow(i+j+1,-1,7) % 7
                  for j in range(d+1)] for i in range(d)]
            assert det([r[:d] for r in a]) == wanted[t][d]
            b = polys[t][d]
            assert all(sum(u*v for u,v in zip(r,b)) % 7 == 0 for r in a)
            l = sum((-1)**j*u for j,u in enumerate(b))
            assert t*(sum(b)*pow(l,-1,7))**2 % 7 in (1,4)
    print("Both moment tables verified for all four residual sizes")

def sample_moments(n):
    # Compute the full rational matrix and inverse, without the recursion.
    a = [[F(1-2*(-1)**(i+j),i+j+1) for j in range(n)] +
         [F(int(i==j)) for j in range(n)] for i in range(n)]
    d = F(1)
    for j in range(n):
        u = a[j][j]
        d *= u
        a[j] = [v/u for v in a[j]]
        for i in range(n):
            if i != j:
                a[i] = [v-a[i][j]*w for v,w in zip(a[i],a[j])]
    assert min(val(x) for row in a for x in row[n:]) >= val(n)
    assert val(d) == -sum(val(2*j+1)+2*val(comb(2*j,j)) for j in range(n))

def sample_taylor(n):
    m = 2*n
    # Coefficients of -log(T/u) times T^j, truncated at T=u.
    for u in (F(-3), F(1,5)):
        for j in range(n,m):
            for i in range(n):
                a = sum(F(comb(j,t)*(-1)**r,r)*comb(r+t,i)*(-1)**(r+t-i)
                        for t in range(j+1) for r in range(1,m-t)
                        if r+t >= i)*u**(j-i)
                b = -F((-1)**(j-i)*factorial(j)*factorial(m-1-j),
                       (j-i)*factorial(i)*factorial(m-1-i))*u**(j-i)
                assert a == b

def sample_falling():
    w = [1]
    for j in range(1,344):
        w = [a-7*(j-1)*b for a,b in zip([0]+w,w+[0])]
        assert w[-1] == 1
        assert all(x % 7**(1+val(j)) == 0 for x in w[:-1])

def valuation(m):
    n = m//2
    L = 0
    while 7**(L+1)<m:
        L += 1
    assert 4*val(n)>3*L
    def vf(t):
        return 0 if t<7 else t//7+vf(t//7)
    vh = -sum(val(2*j+1)+2*(vf(2*j)-2*vf(j)) for j in range(n))
    answers = []
    for sgn in (-1,1):
        v = [0]
        for j in range(m-1):
            v.append(v[-1]+1+val(2-2*n+sgn+2*j))
        answers.append(2*vh-sum(v[n:])+sum(v[:n]))
    assert answers[0] == answers[1]
    return answers[0]

if __name__ == '__main__':
    check_moments()
    for n in list(range(1,16))+[21, 28, 49]:
        sample_moments(n)
    for n in range(1,10):
        sample_taylor(n)
    sample_falling()
    print("Exact moment inverses, Taylor coefficients and falling products verified")
    for h in (1,2):
        for e in (1,2,3):
            k = 7**h
            assert valuation(2*e*k) == -2*e*k*h-e*e*k*(k+(k-1)//6)
    print("Theorem prediction at m = 19208:", valuation(19208))
