"""Base 5. Run with assertions enabled and Python 3.9 or later."""
from fractions import Fraction as F

def area(fn, points):
    return sum((fn(a)+fn(b))*(b-a)/2 for a,b in zip(points,points[1:]))

# All log bounds use log(5)=2 atanh(2/3).
t = F(2,3)
count = 48
log_upper = 2*sum(t**i/i for i in range(1,2*count,2))
log_upper += 2*t**(2*count+1)/((2*count+1)*(1-t*t))
assert log_upper < F('1.609437913')
def cost(x):
    return (max(0,5-2*x/3)+max(0,5-4*x/3)+F(3,2)*max(0,5-x))/10
cost_large = area(cost,[F(5,2),F(15,4),F(5),F(15,2)])
assert cost_large == F(45,32)
R = F(15,16)*log_upper + F('2.358967') + cost_large
assert R < F('5.2740651')
R = F('5.2740651')
knots = (F(15,7),F(5,2),F(5),F(30))
def profile(x):
    return max(0, 1-x/30-3*max(0,5-x)/F(10)-max(0,5-2*x)/F(10))
A = area(profile,knots)/2
assert A == F(655,112)
def clipped_mean(a,b):
    lo,hi = sorted([a,b])
    if hi <= 1:
        return (lo+hi)/2
    if lo >= 1:
        return F(1)
    return 1-(1-lo)**2/(2*(hi-lo))
y = F('1.253748')
scales = [F('28.62204')*F('6.097857')**i for i in range(16)]
X = sorted({F(0),F(1)} | {x/s for s in scales for x in knots if x < s})
H = [y*sum(profile(x*s) for s in scales) for x in X]
J = sum((b-a)*clipped_mean(l,r)/2 for a,b,l,r in zip(X,X[1:],H,H[1:]))
cost_total = R*sum(y/s for s in scales)
weighted = (A-R)/(2*A)
ordinary = J-cost_total
for name,q in [('R',R),('A',A),('half clipped integral',J),
               ('scale cost',cost_total),('ordinary lower bound',ordinary),
               ('weighted lower bound',weighted)]:
    # Outward rounding for human-readable output.
    z = q*10**12
    print(f'{name}: {z//1} to {1+z//1}, in units of 10^-12')
assert ordinary > F('0.0287935')
assert weighted > F('0.0490875')
