"""Independent formulas. No vector method or tables of measurement outcomes."""
from decimal import Decimal as D, getcontext
getcontext().prec=45
def binary(p):
    return -(p*p.ln()+(1-p)*(1-p).ln())/D(2).ln()

def maximum(test):
    low,high=D(0),D(10)
    for _ in range(120):
        mid=(low+high)/2
        if test(mid):
            low=mid
        else:
            high=mid
    return low
def trial(q,overlap):
    h=binary(q)
    extra=binary((1+overlap)/2)
    first=q+(1-q)*extra
    second=1-q+q*extra
    out=[first+h,second+h,D(1),1+h]
    for g,a in [(1,0),(3,1),(1,4),(0,1)]:
        def can_make(t):
            count=max(min(first,second),g*t)
            pair=h-max(0,count-first)-max(0,count-second)+count-g*t
            return count<=1 and pair>=a*t and pair>=count-g*t
        def can_form(t):
            if g<t:
                return False
            return (a+(g-t))>=t*h
        out.extend([maximum(can_make),maximum(can_form)])
    print("case",*(f"{v:.9f}" for v in out))
trial(D(1)/3,D(120)/121)
trial(D("0.5"),D("0.5"))
trial(D("0.75"),D("0.6"))

# For a random four-coloring, two different keys collide with probability 1/4.
# Mean squared distance is 3/4 of the probability that two keys coincide.
from fractions import Fraction
print("bin variance",Fraction(3,4)*Fraction(1+4+9,36))
# All common spacings at least two dividing the circumference. Two free phases.
print("wall pairs",*(sum(k*k for k in range(2,m+1) if m%k==0) for m in range(2,9)))

# Classical conditional probabilities. Off-diagonal coherence in the answer is
# the Gram matrix of square roots of outcome laws indexed by control values.
from math import sqrt
def outcome_law(nums):
    return [sum(nums[j-u] for j in range(4))/(4*sum(nums)) for u in range(4)]
v=[outcome_law(x) for x in ((2,1,1,0),(0,1,0,2))]
w=(1/3,2/3)
fid=sum(w[i]*w[j]*sum(sqrt(m*n) for m,n in zip(v[i],v[j]))
        for i in range(2) for j in range(2))
print(f"formation overlap {fid:.9f}")


# Moments suffice to specify the matched pair, including its correlation.
half=Fraction(1,2)
d=Fraction(1,32)
bplus,bminus=Fraction(11,16),Fraction(5,16)
both=(bplus+d/2)*(bminus+d/2)+d*d/16
fmean=Fraction(5,8)
cov=Fraction(1,256)
p11=fmean**2+cov
def dec(z):
    return D(z.numerator)/D(z.denominator)
# Use conditional entropy for the second flag.
flags=binary(dec(fmean))+dec(fmean)*binary(dec(p11/fmean))+(1-dec(fmean))*binary(dec((fmean-p11)/(1-fmean)))
masks=sum((1-dec(fmean))*binary(D(a)/8)+dec(fmean)*binary(D(a+1)/8) for a in (2,5))
print("record",both,f"{flags+masks:.9f}")

# Parseval applied twice to a length-300 trigonometric polynomial. Compute
# the two autocorrelations symbolically in their nonwrapped frequency range.
p=[D("0.55"),D("0.6"),D("0.65")]
total=D(0)
for w in (p,[1-v for v in p]):
    # The coefficients of the tag are proportional to 1, i, 2.
    a,b,c=w[0].sqrt(),w[1].sqrt(),2*w[2].sqrt()
    norm=(a*a+b*b+c*c)
    total+=(norm**2+2*(b*(a-c))**2+2*(a*c)**2)/(36*300)
pflag=(p[0]+p[1]+4*p[2])/6
print("tag",300,f"{pflag:.9f}",f"{total:.9f}")

# One block for each Hamming weight, counted with multiplicity. Use the
# decrease in binary entropy at fixed trace. No full density matrices.
from math import comb
def by_weight(k,g,u,t):
    defect=D(0)
    for i in range(k+1):
        a=(1-t)*u**i*(1-u)**(k-i)
        b=t*u**(k-i)*(1-u)**i
        q=a/(a+b)
        z=(1-4*q*(1-q)*(1-g**(2*k))).sqrt()
        defect+=comb(k,i)*(a+b)*(binary(q)-binary((1-z)/2))
    normalized=defect/(binary(t)*g**(2*k))
    print("calibration",k,f"{defect:.9f}",f"{normalized:.9f}")
for g,u,t in [(D(1)/2,D(1)/8,D(1)/256),(D(1)/4,D(1)/5,D(1)/128)]:
    by_weight(1,g,u,t)
    by_weight(2,g,u,t)

# Direct positive-part expression in terms of scaled entropies.
for m in [16,64]:
    h=binary(D(2)**(-m))*2**m
    score=max(2*h/(h+3),h/(h+4))
    print("amplification",m,f"{score:.9f}")

