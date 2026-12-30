"""Finite rational checks for the two-adic determinant lemma, using only the standard library."""
from fractions import Fraction as Q
from math import prod
from random import Random
from collections import Counter
from functools import lru_cache

def determinant(M):
    A=[list(map(Q,row)) for row in M]
    d=Q(1)
    for i in range(len(A)):
        j=next((k for k in range(i,len(A)) if A[k][i]),None)
        if j is None:return Q(0)
        if i!=j:A[i],A[j]=A[j],A[i]; d=-d
        u=A[i][i]
        d*=u
        for k in range(i+1,len(A)):
            f=A[k][i]/u
            for l in range(i+1,len(A)):
                A[k][l]-=f*A[i][l]
    return d
@lru_cache(None)
def g(a,j):
    return (sum(Q(2,k)**j for k in range(1,2*a,2)) -
            sum(Q(3,k)**j for k in range(1+a%2,3*a,2) if k%3))
def S(a,b):
    return (g(a,1)-g(b,1))/(b*b-a*a) if a!=b else g(a,2)/(2*a)
def v2(x):
    if not x:return float('inf')
    low=lambda n:(n&-n).bit_length()-1
    return low(x.numerator)-low(x.denominator)
def check(R,C):
    n=len(R);N=max(R+C);L=(8*N*N-1).bit_length()
    U=Counter(R+C)
    T=[]
    for a,m in sorted(U.items()):
        z=a*a
        T.append([z**j for j in range(n)]+[g(a,1)*z**j for j in range(n)])
        if m==2:
            der=[j*z**(j-1) if j else 0 for j in range(n)]
            T.append(der+[g(a,1)*der[j]-g(a,2)*z**j/(2*a) for j in range(n)])
    d=determinant([[S(a,b) for b in C] for a in R])
    cross=prod(a*a-b*b for a in R for b in C if a!=b)
    assert abs(d*cross)==abs(determinant(T))
    energy=0
    for k in range(1,L+1):
        def count(U,j):return Counter(a*a%(1<<k) for a in U if a%2==j)
        for X in (R,C):
            energy+=sum(v*(v-1)//2 for v in count(X,0).values())
        D=count(R,1)
        D.subtract(count(C,1))
        energy+=sum(Q(v*v,4) for v in D.values())
    A,B=(sum(1 for a in X if a%2==0) for X in [R,C])
    counts=2*A*A+2*B*B+(A-B)**2
    val=v2(d)
    assert val>=energy-9*n*L
    assert val>=counts-12*n*L-1
    return float((energy-val)/(n*L)),float((counts-val)/(n*L))
if __name__=='__main__':
    rr=Random(261236233)
    tests=[]
    for n in range(1,10):
        for j in range(10):
            R=rr.sample(range(1,4*n+1),n)
            C=R[:] if j==0 else rr.sample(range(1,4*n+1),n)
            tests.append(check(R,C))
        tests.append(check(list(range(2,2*n+1,2)),list(range(1,2*n+1,2))))
        tests.append(check([(i//2)*8+[1,7][i%2] for i in range(n)],
                           [(i//2)*8+[3,5][i%2] for i in range(n)]))
    print(len(tests),'rational determinant checks passed')
    print('Maximum deficit in units of nL for residue and count bounds',*map(max,zip(*tests)))
