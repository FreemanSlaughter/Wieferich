"""Verify the limits on the base-2 profile estimates.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from math import lcm
from heapq import merge
from fractions import Fraction as Q
from certificate import profile, knots, R, D0
UPPER=[235823665755301,219000840492214,220031766145623,219917176526879,219945619148355,219939260860922,219939810231591,219939610734745]
ENDPOINTS="""\
0.4533085411932424 1
0.2145604281895566 0.2168308120632287
0.07834304373242928 0.172374685165638
0.03732158138220137 0.03767244271040445
0.01363064460325417 0.02999863973285945
0.006488154577402206 0.006551059612167551
0.002369472474815407 0.005214440344593791
0.001128084011122543 0.001138952321605845
0.0004119811529135166 0.0009066492006050163
0.0001961322727076728 0.0001980246440901116
7.162814602942211e-05 0.0001576319603125433
3.410040950139264e-05 3.442931476356319e-05
1.245358906045957e-05 2.740661596343149e-05
5.928836473772721e-06 5.986025513266161e-06
2.165231567253966e-06 4.765024676177848e-06
1.030812078644948e-06 1.040755137592243e-06
3.764561594716133e-07 8.284669054850989e-07
1.792212660320479e-07 1.809501015443351e-07
6.54522449534887e-08 1.440406093534338e-07
3.116017714535213e-08 3.146084726516944e-08
1.137982264291426e-08 2.504343112004598e-08
5.417642923905317e-09 5.470009972056055e-09
1.978560015042752e-09 4.354087465534949e-09
9.420229778485659e-10 9.512016913147207e-10
3.440411805344599e-10 7.569657744935113e-10
1.634728512516147e-10 1.651966198310765e-10
5.964433387451464e-11 1.315136329639376e-10
1.038584578386953e-11 2.308073082498412e-11
"""

def intervals():
    X = []
    for i, line in enumerate(ENDPOINTS.splitlines()):
        l, r = map(Q, line.split())
        assert 0 < l < r <= (X[-1][0] if X else 1)
        X.append((l+(r-l)/10**(13 if i<6 else 9), r))
    assert len(X) == 28
    return X


def maximum(d,X):
    events={}
    a=Q(0)
    for t in knots(d):
        value=profile(d,t)
        successor=next((u for u in knots(d) if u>t),None)
        b=(profile(d,successor)-value)/(successor-t) if successor else Q(0)
        for l,r in X:
            for x,sign in [(l,-1),(r,1)]:
                h=t/x
                events[h]=events.get(h,0)+sign*(b-a)*x*x/2
        a=b
    A=B=C=start=peak=Q(0)
    for end,J in sorted(events.items()):
        candidates=[end]
        if A<0 and start<-B/(2*A)<end:
            candidates.append(-B/(2*A))
        for s in candidates:
            peak=max(peak,(A*s+B)*s+C)
        A+=J
        B-=2*J*end
        C+=J*end*end
        start=end
    assert A==B==C==0
    return peak

def upper_integral(d):
    # alpha=A/D, beta=B/D. Use t=U/(D*j), y=1/t. Every grid y=k/r
    # corresponds to j a multiple of U/(D*r). Include both endpoints.
    D = d.denominator
    A, B = D+d.numerator, D-d.numerator
    divs = {2*A, 2*B, 3*A, 3*B, A+B, A-B}
    U = lcm(*divs)
    start = U//A
    end = 300*U//D
    scale = 10**(24 if d == D0 else 20)
    steps = [U//r for r in divs]
    seq = [range(((start+s-1)//s)*s, end+1, s) for s in steps]

    def value(j):
        # This equals 3*D*j times C_d(t) in §8.1.
        even_a = abs((A*j+U) % (2*U) - U)
        even_b = abs((B*j+U) % (2*U) - U)
        return max(min(U, 3*even_a, 3*(U-even_b)),
                   min(2*U, 3*(U-even_a), 3*even_b))

    j, v = start, value(start)
    total = intervals = 0
    for k in merge(*seq, [end]):
        if k == j:
            continue
        w = value(k)
        total += 1+(scale*U*(k-j)*(v*k+w*j))//(6*D*D*j*j*k*k)
        j, v = k, w
        intervals += 1
    return Q(total,scale)+Q(U,D*end)**2/3  # bound the omitted tail


def symmetric_lower(d):
    alpha, beta = 1+d, 1-d
    log2_upper = Q('0.693147180560')
    if d == D0:
        height = (13+6*d+13*d*d)/4
        integral_g = Q(0)
        integral_n = Q(2,35)-2*d*d
    else:
        height = 2+Q(7,6)*alpha**2
        # G vanishes at 12/11. Its slope changes at 2*beta.
        g_peak = 11*beta/6-1
        g_end = 5*alpha/12-d
        integral_g = (2*beta-Q(12,11))*g_peak/2+(alpha-2*beta)*(g_peak+g_end)/2
        integral_n = (Q(7,24)*(Q(12,7)-alpha)**2
                      + (12*d-Q(12,5))*(d-alpha/6)/2)
    return height - alpha**2*log2_upper - integral_g - integral_n - upper_integral(d)


if __name__=='__main__':
    X=intervals()
    mass=sum(r-l for l,r in X)
    assert mass>Q('.663232144102')
    print("Mass rounded down to 14 decimals",mass*10**14//1, "/ 10^14")
    for d,v in zip(R,UPPER):
        assert maximum(d,X)<Q(v,10**14)
    print("Verified all scales at all eight certified costs",flush=True)
    theta=1-Q(15,100000)
    assert mass*theta>Q('.66313')
    best=1
    for d in [D0]+[Q(i,100000) for i in range(43000,45001)]:
        gap=symmetric_lower(d)-theta*maximum(d,X)
        best=min(best,gap)
        assert gap>Q(28,400**2)+Q(20,200000), (d,float(gap))
    print("Minimum grid slack rounded down",best*10**9//1,"/ 10^9")
    print("Verified a model exceeding 0.66313 for the continuous family")
