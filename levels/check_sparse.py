"""Exact rational verification of missing-mark savings and the orbit counts."""
from fractions import Fraction as Q
from math import gcd

terms=[(Q(11,12),2),(Q(1,12),2),(Q(7,24),1),(Q(17,24),1)]
def area(mask):
    T=[(u,j+2*((mask>>i)&1)) for i,(u,j) in enumerate(terms)]
    def f(y):return min(1,sum(max(0,u-j*y) for u,j in T))
    cuts={Q(0),Q(1),Q(1,8)} | {u/j for u,j in T}
    for a,b in zip(sorted(cuts),sorted(cuts)[1:]):
        active=[(u,j) for u,j in T if u>j*(a+b)/2]
        if not active:continue
        t=(sum(u for u,j in active)-1)/sum(j for u,j in active)
        if a<t<b:cuts.add(t)
    S=Q(0)
    for a,b in zip(sorted(cuts),sorted(cuts)[1:]):
        if b<=Q(1,8):
            S+=b-a
            continue
        assert f(a)+f(b)==2*f((a+b)/2)
        S+=(b-a)*(f(a)+f(b))/2
    return S

def orbits(D):
    U=[i for i in range(D) if gcd(i,D)==1]; f=len(U); N=D//2
    for sign in (1,-1):
        assert len({(1+sign*pow(v,-1,D))%D for v in U})==f
    image={2*pow(v,-1,D)%D for v in U}
    assert len(image)==(f if N%2 else f//2)
    if N%2:return
    assert all(i%4==2 for i in image)
    seen=set()
    for j in U:
        key=frozenset((j,-j%D,(N+j)%D,(N-j)%D))
        assert len(key)==4
        assert sum(t%4==3 for t in key)==2
        assert any(t%4==3 and t!=D-1 for t in key)
        seen.add(key)
    assert len(seen)==f//4

if __name__=='__main__':
    W=area(0)
    S=[W-area(1<<j) for j in (3,2,0)]
    assert W==Q(51,128)
    assert S==[Q(457,3456),Q(1,384),Q(121,1728)]
    assert sum(S[:2])==Q(233,1728)
    assert W-sum(S)/2==Q(341,1152)
    bonus=Q(31,3456)
    for mask in (5,9,12,13):
        losses=[W-area(i) for i in (1,4,8) if i&mask]
        assert W-area(mask)>=sum(losses)+bonus*(len(losses)-1)
    assert W-(sum(S)+bonus)/2==Q(2015,6912)
    for D in range(8,513,2):orbits(D)
    print('single omissions:',*S)
    print('overlap bonus:',bonus)
    print('leading coefficient:',W-(sum(S)+bonus)/2)
