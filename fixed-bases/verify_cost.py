"""Finite rank and area checks for the small prime-base comparison."""
from fractions import Fraction as F
from math import comb
from verify_fixed import sixth, reduce_matrix


def one_class(n, lam, b, K, s, h):
    # p^{-1} = +/- b modulo n. h selects the third of 0<t/p<1.
    d = (n+1)//2
    inv = pow(b if b%2 else b+n, -1, 2*n)
    z = F(2*h+1, 6)
    counts = [0]*d
    samples = []
    for j in range(-(K//2), (K+1)//2):
        sign = 1 if j >= 0 else -1
        length = abs(z+2*j)
        r = (sign*(s+2*j)) % (2*n)
        k = r*inv % (2*n)
        i = (min(k, 2*n-k)-1)//2
        plus = [F(2*n,a) for a in range(1,int(length)+1)
                if (a-r) % (2*n) in (2*b, 2*n-2*b)]
        minus = [F(6*n,a) for a in range(1,int(3*length)+1)
                 if (a-3*r) % (6*n) in (n, 5*n)]
        A = sum(plus) - sum(minus)
        counts[i] += 1
        samples.append((j,i,A,None))
        if i == d-1:
            B = F(sign,n)*(sum(x*x for x in minus)-sum(x*x for x in plus))
            counts[i] += 1
            samples.append((j,i,A,B))
    R = sum(comb(w,2) for w in counts)
    v = len(samples)
    q, rem = divmod(v,d)
    excess = R-d*comb(q,2)-rem*q
    if not excess:
        return 0
    rows = []
    for j,i,A,B in samples:
        row = []
        basis = [lam[-1]*int(i==k)-lam[k]*int(i==d-1) for k in range(d-1)]
        for e in range(q+1):
            val = j**e
            coeff = val if B is None else e*j**(e-1) if e else 0
            row.extend(c*coeff for c in basis)
            row.append(A*coeff + (B*val if B is not None else 0))
        rows.append(row)
    # Leading determinant needs independent lower columns and full row rank.
    mandatory = q*d
    deficiency = mandatory-reduce_matrix(rows, 0, mandatory)[0]
    if rem:
        deficiency = max(deficiency, v-reduce_matrix(rows, 0, mandatory+d)[0])
    return excess-deficiency


def area(n,K,h):
    # Endpoints of the allowed interval in t/p are affine functions of m/p.
    # Integrate in x=p/m. For odd K, 0<z<1-|n/x-K|.
    # For even K, |n/x-K|<z<1. Only x<=n/2 is used.
    def length(x):
        top = x-abs(n-K*x)
        g = h if K%2 else 2-h
        return max(0,min(x/3,top-g*x/3))
    points = sorted({F(0),F(n,2)} | {
        F(3*n, 3*K+r) for r in range(-3,4) if 3*K+r >= 6})
    return sum((y-x)*(length(x)+length(y))/2 for x,y in zip(points,points[1:]))


def cost(n, limit):
    _, weights, _ = sixth(n)
    lam = tuple(weights[3*i] for i in range(1,n+1,2))
    assert all(lam) and not sum(lam)
    value = F(n,2)
    for K in range(2,limit+1):
        for h in range(3):
            dx = area(n,K,h)
            if not dx:
                continue
            extra = sum(one_class(n,lam,b,K,s,h)
                        for b in range(1,(n+1)//2) for s in range(1,2*n,2))
            value += dx*extra/(n*(n-1))
    # Beyond limit, excess <= floor(d/2), square classes <= p/2
    d = (n+1)//2
    return value + (d//2)*F(n*n,4*limit*limit)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for n in (5,7):
        c = cost(n, 13)
        assert c == {5:F(23174621,8900892), 7:F(61873199,16061760)}[n]
        # Bound log(n)=2*atanh((n-1)/(n+1)) including the geometric tail.
        r = F(n-1, n+1)
        log_upper = 2*sum(r**k/k for k in range(1,80,2))
        log_upper += 2*r**81/(81*(1-r*r))
        upper = c+F(3*n,4*(n-1))*log_upper+n*(F(3,16)+F(n-2,8*(n-1)))
        stated = {5:F('5.520'), 7:F('7.598')}[n]
        assert upper < stated
        gain = F(14*n,3*(n-1))
        assert (stated < gain) == (n == 5)
        print(f"n={n}, intermediate cost <= {c}, total cost < {stated}, gain {gain}")
