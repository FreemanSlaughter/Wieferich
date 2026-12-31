"""Third-level test for signed base-seven grids. Standard library only."""
from math import isqrt, prod
from collections import Counter

I = (2,10,8)
L = (-4,-2,6)

def prime(p):
    return p >= 2 and all(p % j for j in range(2,isqrt(p)+1))

def logquot(p):
    q=(pow(7,p-1,p**3)-1)//p
    return (q-p*pow(2,-1,p*p)*q*q)%(p*p)

def window(u,b,p):
    sign=1 if u>0 else -1
    value=0
    for j in range((sign*(u-b)-1)%14+1,abs(u),14):
        value+=14*pow(j//p,-1,p**3) if j%p==0 else 14*p*pow(j,-1,p*p)
    return value%p**3

def polydiff(points,p):
    n=p**3; m=len(points)
    A=[[0]*m for _ in range(m)]
    for u,d in points:
        coeff=[1]; den=1
        for t,w in points:
            if u==t:continue
            den=den*(u-t)%n
            coeff=[(x-t*y)%n for x,y in zip([0]+coeff,coeff+[0])]
        v=d*pow(den,-1,n)%n
        for j in range(m):
            for i,c in enumerate(coeff):A[i][j]=(A[i][j]+c*v)%n
            v=v*u%n
    return A

def smith(A,p):
    """Return four multiplicities at levels -1,0,1,>=2 of A/p."""
    out=[]; A=[row[:] for row in A]
    for n in (p**3,p*p,p):
        d=len(A)
        while A:
            ij=next(((i,j) for i,row in enumerate(A)
                    for j,x in enumerate(row) if x%p),None)
            if ij is None:break
            i,j=ij
            piv=A.pop(i); u=pow(piv.pop(j),-1,n)
            piv=[a*u%n for a in piv]
            for i,row in enumerate(A):
                a=row.pop(j)
                A[i]=[(b-a*c)%n for b,c in zip(row,piv)]
        out.append(d-len(A))
        A=[[a//p for a in row] for row in A]
    return (*out,len(A))

def run(m,p):
    assert 7*m+56<2*p and p<7*m-28 and prime(p) and m%2==0
    n=p**3; h=pow(14,-1,p)
    A=[[0]*m for _ in range(m)]
    S=range(7,p,14)
    k=0; weighted=0
    for i,w in zip(I,L):
        c=lambda a:sum(14*pow(14*j-a*p,-1,p*p) for j in range(1,a*p//14+1))
        C=c(i)-c(i-1); weighted+=w*C
        nodes=[]
        for j in range(-m//2,m//2):
            u=14*j+(7-i*p)%14
            pg=(window(u,7,p)-window(u,6*p%14,p))%n
            x=(u+i*p)%(14*p)
            assert x%14==7
            H=sum(pow(r,-2,p) for r in range(1,x//14+1))
            F=0
            for z in S:
                a=u-z+p
                if a%p==0:
                    assert i==2 and x==z and a==-p
                    F+=14*pow(a//p,-1,n)
                    k+=1
                else:
                    F+=p*14*pow(a,-1,p*p)
            assert (pg-F+p*C-p*p*h*H)%n==0
            nodes.append((u,pg))
        M=polydiff(nodes,p)
        for j,row in enumerate(M):
            for t,y in enumerate(row): A[j][t]=(A[j][t]+w*y)%n
    q=logquot(p)
    assert (weighted+7*q)%(p*p)==0
    for j in range(m):A[j][j]=(A[j][j]-7*p*q)%n
    data=[]
    for alpha in (0,1,-1):
        B=[row[:] for row in A]
        for j in range(m):B[j][j]=(B[j][j]+7*p*p*alpha)%n
        counts=smith(B,p)
        assert counts[:2]==(k,len(S)-k)
        assert counts[-1]<=10
        data.append(counts[-1])
    return data

if __name__=='__main__':
    p=491531
    assert prime(p) and logquot(p)%p==0
    print('Genuine q2:',logquot(p)//p)
    hist=[Counter() for _ in range(3)]
    for m in (24,28,32,36,40):
        for p in range(7*m//2+29,7*m-28):
            if prime(p):
                for h,r in zip(hist,run(m,p)):h[r]+=1
    for a,h in zip((0,1,-1),hist):
        print('Model q2',a,': histogram of counts >=2',dict(h))
