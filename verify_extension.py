"""Exact certificate for the directed base-2 estimates. See extension.tex.
Run with certificate.py from the main draft on the Python path.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from fractions import Fraction as F
from math import lcm
from certificate import R, check, D0

def log_lower(x):
    assert x>=1
    e=0
    while x>=2:
        x/=2
        e+=1
    def approx(t):
        u=(t-1)/(t+1)
        return sum(2*u**i/i for i in range(1,52,2))
    return approx(x)+e*approx(F(2))

def directed(d,h):
    a,b=1+d,1-d
    assert 0<h<=F(1,400) and (d==D0 or F('.436')<=d<=F('.445'))
    D=lcm(d.denominator,8*h.denominator)
    A,B,H=(int(x*D) for x in (a,b,h))
    # Reciprocal grid includes all turns and crossings of both local functions.
    grid={A,B,2*H}
    grid|={k*(x+i*H) for x in (A,B) for i in (-1,1) for k in (1,2,3)}
    grid|={A+i*B+j*H for i in (-1,1) for j in (-2,0,2)}
    # A node (x,j) denotes x/(Dj). Different x/j differ by at least 1/M^2.
    cut=H//8
    M=max(grid)//cut+1
    pts={(x,j) for x in grid for j in range(1,x//cut+1) if x<j*(A+H)}
    pts|={(A+H,1),(cut,1)}
    nodes=iter(sorted(pts,key=lambda q:q[0]*M*M//q[1],reverse=True))
    def value(x,j):
        u,v=(abs((w*j+x)%(2*x)-x) for w in (A,B))
        # The result is 6Dj times the combined lower bound given in the paper.
        C=sum(max(0,min(x,3*(u+r),3*(x-v-r)),
                    min(2*x,3*(x-u-r),3*(v+r))) for r in (-H*j,H*j))
        r=H*j
        G=min(x,3*max(0,min(r-u,x-v-r),min(r-x+u,v-r),
                       min(r-v,x-u-r),min(r-x+v,u-r)))
        B0=3*min(abs(u+v-x),abs((2*r+x)%(2*x)-x))
        return C+G,B0
    x,j=next(nodes)
    v,z=value(x,j)
    scale=10**24
    integral=0
    for y,k in nodes:
        w,q=value(y,k)
        integral+=scale*(x*k-y*j)*max(v*k+w*j,z*k+q*j)//(12*D*D*j*j*k*k)
        x,j,v,z=y,k,w,q
    if d==D0:
        height=2*a*a+5*b*b/4+(a-b)*h+21*h*h/4
        common=F(2,35)-2*d*d-2*h*h+h*h/2
    else:
        height=2+7*a*a/6+a*h/3+25*h*h/6
        above=F(7,24)*(F(12,7)-a-h)**2 + (12*d-F(12,5))*(d-a/6)/2-h*h
        below=((11*b/6-1)*(2*b-F(12,11))/2+
               (a+h-2*b)*(11*b/6-1+5*(a+h)/12-d)/2-h*h)
        common=above+below
    saving=h*h*(F(3,2)+log_lower(d/h)+log_lower(1/(1-d*d))/2
                -h*h/12*(1/(d*d-h*h)+1/(1-h*h)))
    cost=height-common-(a*a+2*h*h)*log_lower(F(2))-saving-F(integral,scale)
    return cost,integral

if __name__=='__main__':
    # The rows follow the parameter order in certificate.py.
    table = [
        (720, 235823665755301),
        (1992, 219000840492214),
        (1962, 220031766145623),
        (2074, 219917176526879),
        (2071, 219945619148355),
        (2082, 219939260860922),
        (2082, 219939810231591),
        (2082, 219939610734745),
    ]
    assert len(table) == len(R)
    for d, (h, expected) in zip(R, table):
        cost, integral = directed(d, F(h, 10**6))
        bound = 1 + cost*10**14//1
        assert bound == expected
        print("d", d, "width in millionths", h, "integral", integral, "cost", bound)
        R[d] = F(bound, 10**14)
    area, total = check()
    natural = 1-area+total
    weighted = R[D0]*385/1728
    assert natural < F("0.6632321441158")
    assert weighted < F("0.5254173108553")
    for label, value in [("natural", natural), ("weighted", weighted)]:
        print(label, 1+value*10**13//1, "/ 10^13 (rounded up)")
