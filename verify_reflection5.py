"""Exact independent arithmetic for the small-prime reflection bound."""
from fractions import Fraction as F
from math import comb
from functools import lru_cache

def indices(K):
    return range(-(K//2),(K+1)//2)

def excess(s,K):
    a = [(s+2*j)%10 for j in indices(K)]
    w = 2*a.count(5), a.count(1)+a.count(9), a.count(3)+a.count(7)
    q,r = divmod(sum(w),3)
    return sum(w),sum(comb(z,2) for z in w) - 3*comb(q,2) - q*r

@lru_cache(None)
def entry(j,s,e,li):
    # The two signs of p modulo 10 give the same test.
    p = 1+2*e
    f = F(2*li+1,6)
    u = abs(f+2*j)
    b = ((s+2*j)*(1 if j>=0 else -1))%10
    c = 0 if b==5 else 2 if b*p%10 in (1,9) else 13
    def g(i):
        hi = sum(F(10,a)**i for a in range(1,int(u)+1) if (a-b)%10 in (2*p,10-2*p))
        lo = sum(F(30,a)**i for a in range(1,int(3*u)+1) if a%3 and (a-3*b)%10==5)
        return hi-lo
    return c, g(1), (1 if j<0 else -1)*g(2)/F(5) if c==0 else 0

table = [[], [5], [1,5,7], [1,5,9], [1], [], [1], [1,5,9], [1,5,7], [5]]
tested = 0
for K in range(2,102):
    for s in (1,3,5,7,9):
        v,d = excess(s,K)
        assert d == int(s in table[K%10])
        if not d:
            continue
        js = set(indices(K))
        refl = {1:-1, 5:0, 7:-2, 9:1}[s]
        skipped = {j for j in js if refl-j not in js}
        assert len(skipped) <= 1
        assert v%6 in ((3,) if skipped else (2,4))
        q,r = divmod(v,3)
        n_even = 3*((q+1)//2)+r*(q%2==0)
        assert max(n_even,v-n_even) > (v-len(skipped))//2+len(skipped)
        for e in range(2):
            for li in range(3):
                if (s==7 and e) or (s==9 and li==2):
                    continue
                for j in js:
                    c,a,b = entry(j,s,e,li)
                    if j in skipped:
                        assert c != 0
                    else:
                        assert (c,a,-b) == entry(refl-j,s,e,li)
                tested += 1

def tent(K,a,top):
    if top<=F(5,K+a):
        return 0
    t = [F(5,K+a),F(5,K),F(5,K-a)]
    t = sorted({min(top,x) for x in t})
    def h(x):
        return a*x-abs(5-K*x)
    return sum((y-x)*(h(y)+h(x))/2 for x,y in zip(t,t[1:]))

N = 2000
area = F(0)
for K in range(7,N):
    if K%10 in (2,8):
        t = tent(K,F(1),F(1))/20
        assert t == F(5,4*K*(K*K-1))
        area += t
    if K%10 in (3,7):
        t = tent(K,F(1,3),F(1))/10
        assert t == F(5,2*K*(9*K*K-1))
        area += t
upper = area+F(1,(N-1)**2)
assert F('0.0047995') < area < upper < F('0.004800')
print("Exact reflection cases",tested)
print("Cost beyond the first two tents between",float(area),"and",float(upper))
for x,add,limit in [(F(5,2),F(5,96),F('2.567300')), (F(15,8),F(5,1536),F('1.893472'))]:
    a = tent(2,F(1),x)/20
    b = tent(3,F(1,3),x)/10
    assert a==add and b==F(1,96)
    assert x+a+b+upper < limit
    print("Cutoff",x,"total cost at most",float(x+a+b+upper))

# The unscaled argument when p is congruent to 1 or -1 modulo 10.
for K in (2,3,4):
    for li in range(3):
        h = int(li==2)
        for i,s in enumerate((1,3,5,7,9)):
            js = list(indices(K))
            ks = [entry(j,s,0,li)[0] for j in js]
            singular = [[-2,1],[-2,-1],[-2],[1],[-2,-1,0,1] if h else [-2,-1]][i]
            singular = [j for j in singular if j in js]
            doubles = ks.count(0)
            repeated = sum(comb(ks.count(d),2) for d in (2,13))
            f = F(2*li+1,6)
            for j in js:
                u = abs(f+2*j)
                b = ((s+2*j)*(1 if j>=0 else -1))%10
                mark = any((a-b)%10 in (2,8) for a in range(1,int(u)+1)) or any(a%3 and (a-3*b)%10==5 for a in range(1,int(3*u)+1))
                assert mark == (j in singular)
                if mark and entry(j,s,0,li)[0]==0:
                    assert (K,s)==(4,9)
            regular = [entry(j,s,0,li)[0] for j in js if j not in singular]
            loss = repeated+int(bool(singular))-sum(regular.count(b)//2 for b in (0,2,13))
            if (K,s)==(4,9):
                loss = repeated+1
            bound = [[0,1,0,0,1],[1,1,0,1,1+h],[2,2,1,1,2]][K-2][i]
            assert loss <= bound,(K,s,li,loss,bound)
for top,saving,limit in [(F(15,8),F(55,768),F('1.821858')),(F(5,2),F(5,24),F('2.358967'))]:
    gain = ((F(5,3)-F(5,4))*F(1,6)+(top**2-F(25,9))/10)/2
    assert gain == saving
    cost = top+tent(2,F(1),top)/20+tent(3,F(1,3),top)/10+upper-gain
    assert cost<limit
    print("Cutoff",top,"improved total cost at most",float(cost))
