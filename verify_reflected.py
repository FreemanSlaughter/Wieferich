"""Exact certificate for the reflected-class refinement.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
Run alongside certificate.py and verify_extension.py with Python 3.9+.
Use --short for the earlier odd cap of t/2 in Section 1.
"""
import sys
from fractions import Fraction as F
from math import lcm
from certificate import R, check, D0
from verify_extension import log_lower

# D0 remains the small-profile key in certificate.py.
short = __name__ == '__main__' and sys.argv[1:] == ['--short']
DSTAR=F('.080952' if short else '.080949')
assert F('.080')<=DSTAR<=F('.082')


def reflected(d,h):
    a,b=1+d,1-d
    assert 0<h<=F(4,1000) and (d==DSTAR or F('.436')<=d<=F('.445'))
    D=lcm(d.denominator,16*h.denominator)
    A,B,H=(int(x*D) for x in (a,b,h))
    # Nodes are x/(Dj). Add all breakpoints of the reflected widths.
    grid={A,B,2*A,2*B,2*H,6*H}
    grid|={k*(x+i*H) for x in (A,B) for i in (-1,1) for k in (1,2,3)}
    grid|={A+i*B+j*H for i in (-1,1) for j in (-2,0,2)}
    cut=H//16
    M=max(grid)//cut+1
    pts={(x,j) for x in grid for j in range(1,x//cut+1) if x<j*(A+H)}
    pts|={(A+H,1),(cut,1)}
    nodes=iter(sorted(pts,key=lambda q:q[0]*M*M//q[1],reverse=True))

    def value(x,j):
        # t=x/(Dj). Return six times the lower bound times Dj.
        a0,b0,r=A*j,B*j,H*j
        u,v=abs((a0+x)%(2*x)-x),abs((b0+x)%(2*x)-x)
        C=sum(max(0,min(x,3*(u+i),3*(x-v-i)),
                    min(2*x,3*(x-u-i),3*(v+i))) for i in (-r,r))
        G=min(x,3*max(0,min(r-u,x-v-r),min(r-x+u,v-r),
                       min(r-v,x-u-r),min(r-x+v,u-r)))
        B0=3*min(abs(u+v-x),abs((2*r+x)%(2*x)-x))
        if x>6*r:
            return max(C+G,B0)

        def widths(P,Q,cap):
            # Remainders are distances down to the previous allowed offset.
            i,s=divmod(P-r,2*x)
            j,t=divmod(Q+r+x,2*x)
            k,z=divmod(P+r,2*x)
            l,w=divmod(Q-r+x,2*x)
            u=i+j-k-l
            assert -1<=u<=1
            eR=min(cap,6*min(s,t,2*x-z,2*x-w))
            eC=min(cap,6*min(z,w,2*x-s,2*x-t))
            return (1+u)*eR//2,(1-u)*eC//2,u
        er,ec,de=widths(a0,b0,2*x)
        # For odd parity exchange the roles of columns and rows.
        oc,orr,do=widths(b0,a0,3*x if short else 4*x)
        S=B0+min(er,ec)+min(orr,oc,3*x//2)
        U=(er+ec+(orr+oc)//2 if de==0 and do!=0 else
           orr+oc+(er+ec)//2 if do==0 and de!=0 else 0)
        return max(U,C+G,S,max(er,oc)+max(ec,orr))

    x,j=next(nodes)
    scale=10**24
    integral=0
    for y,k in nodes:
        if x*k!=y*j:
            # Arithmetic midpoint has numerator x*k+y*j and denominator 2*D*j*k.
            v=value(x*k+y*j,2*j*k)
            integral+=scale*(x*k-y*j)*v//(12*D*D*j*j*k*k)
        x,j=y,k
    if d==DSTAR:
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
    table = [
        (1356, 235823616560401),
        (3129, 219000622955831),
        (2923, 220031563416757),
        (2902, 219916969579664),
        (2914, 219945411185987),
        (2912, 219939052988034),
        (2912, 219939602346734),
        (2912, 219939402854154),
    ]
    if short:
        table = [
            (1330, 235823620894750),
            (3033, 219000645796183),
            (2845, 220031583386850),
            (2816, 219916989269921),
            (2838, 219945431073201),
            (2835, 219939072826224),
            (2836, 219939622189633),
            (2835, 219939422696044),
        ]
    print("Odd cap", "t/2" if short else "2t/3")
    assert len(table) == len(R)
    for key, (h, expected) in zip(R, table):
        d = DSTAR if key==D0 else key
        cost, integral = reflected(d, F(h, 10**6))
        bound = 1 + cost*10**14//1
        assert bound == expected
        print("d", d, "width in millionths", h, "integral", integral, "cost", bound, flush=True)
        R[key] = F(bound, 10**14)
    area, total = check()
    natural = 1-area+total
    weighted = R[D0]*385/1728
    assert natural < F("0.6632319302809" if short else "0.6632319065888")
    assert weighted < F("0.5254172109056" if short else "0.5254172012486")
    for label, value in [("natural", natural), ("weighted", weighted)]:
        print(label, 1+value*10**13//1, "/ 10^13 (rounded up)")
