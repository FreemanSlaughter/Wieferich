"""Exact checks of the simultaneous p-adic balancing formula, using standard Python."""
from verify_partitions import *
def val(x,p):
    assert x
    z=0
    a,b=x.numerator,x.denominator
    while a%p==0:
        a//=p
        z+=1
    while b%p==0:
        b//=p
        z-=1
    return z
def balance(R,C,p):
    common=sorted(set(R)&set(C))
    powers=[p]
    while powers[-1]<=max(R+C)**2:powers.append(powers[-1]*p)
    singles=sorted(set(R)^set(C),key=lambda a:[a*a%d for d in powers])
    A,B=common+singles[::2],common+singles[1::2]
    ideal=0
    for d in powers:
        def difference(X,Y):
            D=Counter(x*x%d for x in X)
            D.subtract(Counter(y*y%d for y in Y))
            return D.values()
        assert max(map(abs,difference(A,B)))<=1
        ideal+=sum(j*j//4 for j in difference(R,C))
    orig=determinant([[S(a,b) for b in C] for a in R])
    new=determinant([[S(a,b) for b in B] for a in A])
    assert val(orig/new,p)==ideal
    return ideal
if __name__=='__main__':
    rr=Random(10387)
    for p in [2,3,5,7,13,23]:
        tests=[balance(rr.sample(range(1,4*n+1),n),rr.sample(range(1,4*n+1),n),p)
               for n in range(1,11) for j in range(5)]
        print(p,len(tests),'exact checks passed. Largest gain',max(tests))
