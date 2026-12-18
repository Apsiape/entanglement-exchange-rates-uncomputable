"""Independent finite checks, using vectors, explicit intersections and arrays."""
from itertools import combinations, product
from math import atan2, cos, sin, sqrt, log2
from fractions import Fraction as F

def spectrum(m):
    v=[row[:] for row in m]
    n=len(v)
    for _ in range(100):
        i,j=max(combinations(range(n),2),key=lambda e:abs(v[e[0]][e[1]]))
        if abs(v[i][j])<1.e-15:
            break
        a=atan2(2*v[i][j],v[i][i]-v[j][j])/2
        c,s=cos(a),sin(a)
        for k in range(n):
            v[i][k],v[j][k]=c*v[i][k]+s*v[j][k],-s*v[i][k]+c*v[j][k]
        for k in range(n):
            v[k][i],v[k][j]=c*v[k][i]+s*v[k][j],-s*v[k][i]+c*v[k][j]
    else:
        raise ValueError("Jacobi convergence")
    return [v[k][k] for k in range(n)]

def entropy(a):
    assert abs(sum(a)-1)<1.e-10 and min(a)>-1.e-10
    return -sum(x*log2(x) for x in a if x>1.e-14)

def vector_case(p,c):
    w={}
    for d,i in product(range(2),repeat=2):
        for k,z in enumerate(([1,0],[c,sqrt(1-c*c)])[i]):
            a,b=(i,k) if d==0 else (k,i)
            w[2*d+a,2*d+b,i]=sqrt((p,1-p)[d]/2)*z
    ent=[]
    for leg,n in enumerate((4,4,2)):
        matrix=[[0.]*n for _ in range(n)]
        for x,l in w.items():
            for y,r in w.items():
                if x[:leg]+x[leg+1:]==y[:leg]+y[leg+1:]:
                    matrix[x[leg]][y[leg]]+=l*r
        ent.append(entropy(spectrum(matrix)))
    a,b,h=ent
    joint=entropy([sum(z*z for (j,k,l),z in w.items() if j//2==d and i==l)
                   for d,i in product(range(2),repeat=2)])
    output=[a,b,h,joint]
    # Intersect the output and supply polygons with four different rays.
    for x,y in ((1.,0.),(3.,1.),(1.,4.),(0.,1.)):
        constraints=[(1,0,h),(1,1,a),(1,1,b),(2,1,a+b-joint+h)]
        for ray,lines in [((x,y),constraints),((h,joint),[(1,0,x),(0,1,x+y)])]:
            t=min(r/(i*ray[0]+j*ray[1]) for i,j,r in lines if i*ray[0]+j*ray[1]>0)
            output.append(t)
    print("case"," ".join("%.9f"%x for x in output))

for p,c in [(1/3,120/121),(.5,.5),(.75,.6)]:
    vector_case(p,c)

# Independent pair of binary messages. For a fixed i there are 3 possible d keys.
q=[F(1,6),F(1,3),F(1,2)]
acc=F()
for a,b in product(product(range(2),repeat=3),repeat=2):
    mass=[sum(q[k] for k in range(3) if (a[k],b[k])==m)
          for m in product(range(2),repeat=2)]
    acc+=sum((z-F(1,4))**2 for z in mass)
print("bin variance",acc/64)

# Test wall bits on ordinary cycles of length 2..8. Require both axes nonempty.
# Propagate the diagonal and enumerate all initial automaton bits on each orbit.
def passes(x,y):
    n=len(x)
    for phase in range(n):
        word=[(x[t],y[(t+phase)%n]) for t in range(n)]
        if (1,1) in word and any(a!=b for a,b in word):
            return False
        start={0,1}
        pairs={(v,v) for v in start}
        for a,b in word:
            if a==b==1:
                pairs={(t,z) for t,_ in pairs for z in start}
            elif a!=b:
                pairs={(t,1-u) for t,u in pairs if u==b}
        if all(t!=u for t,u in pairs):
            return False
    return True

counts=[]
for n in range(2,9):
    valid=[v for v in product(range(2),repeat=n)
           if any(v) and not any(a*b for a,b in zip(v,v[1:]+v[:1]))]
    counts.append(sum(passes(x,y) for x in valid for y in valid))
print("wall pairs",*counts)

# COHERENT FORMATION: distribution of a control, two conditional rows, uniform pair D=4.
# Apply a diagonal measurement on A for each outcome and shift A,B together.
controls=[F(1,3),F(2,3)]
rows=[[F(1,2),F(1,4),F(1,4),0],[0,F(1,3),0,F(2,3)]]
total=0.
for s in range(4):
    overlap=0.
    for i,j in product(range(2),range(4)):
        inp=sqrt(controls[i]/4)
        out=inp*sqrt(rows[i][(j+s)%4])
        overlap+=out*sqrt(controls[i]*rows[i][(j+s)%4])
    total+=overlap**2
print("formation overlap %.9f"%total)


# Two different four-atom laws. Explicit conditional Bernoulli draws give
# the same 16-entry paired-record distribution.
def law(x,y):
    p=(y*y-F(1,16))/(y*y-x*x)
    return [(F(1,2)+s*z,m/2) for z,m in ((x,p),(y,1-p)) for s in [-1,1]]
def record(distribution):
    out={}
    for f,g,i,j in product(range(2),repeat=4):
        prob=F()
        for z,m in distribution:
            a=F(1,2)+z/4
            b,c=F(5+f,8),F(2+g,8)
            prob+=m*(a if f else 1-a)*(a if g else 1-a)*(b if i else 1-b)*(c if j else 1-c)
        out[f,g,i,j]=prob
    assert sum(out.values())==1
    return out
first=record(law(F(1,10),F(2,5)))
second=record(law(F(1,6),F(1,3)))
assert first==second
print("record",sum(z for (f,g,i,j),z in first.items() if i*j),
      "%.9f"%entropy([float(p) for p in first.values()]))

# Explicit Fourier contractions for tag degree h = 0,1,2.
from cmath import exp
from math import pi
M=300
phase=[exp(2j*pi*s/M) for s in range(M)]
tags=[[z**h/sqrt(M) for z in phase] for h in range(3)]
# Calculate after the two local negative Fourier transforms for each sum of indices.
for h,row in enumerate(tags):
    result=[sum(row[s]*phase[-(s*a)%M]*phase[-(s*b)%M]
                for s in range(M))/M for a,b in ((t//2,t-t//2) for t in range(M))]
    assert max(abs(val-(k==h)/sqrt(M)) for k,val in enumerate(result))<1.e-12
# Test the interference on a specific non-diagonal state. Average the flags
# at fixed Fourier outcome, then sum all outcomes.
amps=[1/sqrt(6),1j/sqrt(6),2/sqrt(6)]
probs=[.55,.6,.65]
all_probs=[]
for f in [0,1]:
    for s in range(M):
        val=sum(amps[h]*tags[h][s]*sqrt(p if f else 1-p) for h,p in enumerate(probs))
        all_probs.append(abs(val)**2)
assert abs(sum(all_probs)-1)<1.e-12
print("tag",M,"%.9f"%sum(all_probs[M:]),"%.9f"%sum(v*v for v in all_probs))

# Average quantum projectors using all latent signs and noise signs.
def tensor(a,b):
    return [x*y for x in a for y in b]
def signal(v,y):
    return [sqrt(1-v),y*sqrt(v)]
def calibration(k,g,u,t):
    size=2**(k+1)
    mat=[[0.]*size for _ in range(size)]
    for z in product([-1,1],repeat=2*k):
        x,noises=z[:k],z[k:]
        weight=.5**k
        parity=1
        vec=[1.]
        for a,b in zip(x,noises):
            weight*=(1+b*g)/2
            parity*=a
            vec=tensor(vec,signal(u,a*b))
        vec=tensor(signal(t,parity),vec)
        for a,b in product(range(size),repeat=2):
            mat[a][b]+=weight*vec[a]*vec[b]
    diagonal=[mat[i][i] for i in range(size)]
    defect=entropy(diagonal)-entropy(spectrum(mat))
    print("calibration",k,"%.9f"%defect,"%.9f"%(defect/entropy([t,1-t])/g**(2*k)))
for g,u,t in [(1/2,1/8,1/256),(1/4,1/5,1/128)]:
    for k in (1,2):
        calibration(k,g,u,t)

# Check score amplification using a finite set of abstract score pairs.
def binary_ent(z):
    from math import log, log1p
    return -z*log2(z)-(1-z)*log1p(-z)/log(2)
for m in (16,64):
    p=1/m**2
    r=2.**-m
    need=p*binary_ent(r)/r-binary_ent(p)
    lo,hi=0,.5
    for _ in range(100):
        mid=(lo+hi)/2
        if binary_ent(mid)<need:
            lo=mid
        else:
            hi=mid
    vals=[(binary_ent(p)+p*x+binary_ent(lo))/(binary_ent(r)+r*y)
          for x,y in [(1,3),(2,1),(3,4)]]
    est=binary_ent(r)/r*max(0.,1-min(vals)*r/p)
    assert est<=2<=est+16/(binary_ent(r)/r)
    print("amplification",m,"%.9f"%est)

