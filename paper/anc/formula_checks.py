"""Independent formulas and linear algebra. Run with python -I -B formula_checks.py."""
import hashlib
import math
from fractions import Fraction
from itertools import product
from decimal import Decimal, getcontext

def flags_by_moments():
    half=Fraction(1,2)
    a=Fraction(1,16)
    first=half+a*half
    second=half**2+a*half+a*a*Fraction(5,16)
    print("flags", 1-2*first+second,first-second,first-second,second,
          "bilinear",(first+second)/3)

def type_by_stabilizer():
    weights=[Fraction(1,10),Fraction(2,10),Fraction(3,10),Fraction(4,10)]
    total=sum(weights)
    n,k=5,3
    size=math.comb(n,k)
    stabilizer=math.prod(math.factorial(j) for j in (k,n-k))
    single=Fraction(stabilizer,math.factorial(n))
    print("columns",size,"norm2",total*size*single,"outcome",total*single/stabilizer)

def xor_change_of_coordinates():
    # Rows describe the output coordinates as linear forms in (u,r,s,bell).
    rows=[[1,0,0,0],[0,0,1,0],[1,1,1,0],[0,1,0,1]]
    for i in range(4):
        rows[i]+=[int(i==j) for j in range(4)]
    for j in range(4):
        k=next(k for k in range(j,4) if rows[k][j])
        rows[k],rows[j]=rows[j],rows[k]
        for i in range(4):
            if i!=j and rows[i][j]:
                rows[i]=[(x+y)%2 for x,y in zip(rows[i],rows[j])]
    ident=[[int(i==j) for j in range(4)] for i in range(4)]
    assert [r[:4] for r in rows]==ident
    # Gauss-Jordan has produced the inverse in columns 4..7. Work with
    # masks of linear forms in the independent new bits (u,s,f,outcome).
    def vector(row):
        return sum(b<<j for j,b in enumerate(row))
    u,r,s,bell=[vector(row[4:]) for row in rows]
    x,y,f,outcome=map(vector,ident)
    recovered_r=bell^outcome
    recovered_s=recovered_r^x^f
    assert (x,y)==(u,s) and recovered_s==y
    assert recovered_r^x^f^recovered_s==0
    # Average character on the output subspace, up to a global phase.
    size=2**(len(rows)-1)
    squared=[]
    for phase in (0,r^recovered_r,s^recovered_s,r^recovered_r^s^recovered_s):
        character=math.prod(1+(-1)**int(bool(phase & b)) for b in (x,y,f))
        squared.append(Fraction(character**2,size**2))
    assert len(set(squared))==1
    print("coherent",size,"fidelity2",min(squared))

def tensor_formula(extra):
    M,L=4,2
    if extra:
        b=Fraction(M*(L-1),(M+2)*(M-1))
        a=1-2*b/M
    else:
        a=Fraction(M*M-L,M*M-1)
        b=Fraction(M*(L-1),M*M-1)
    entries=[]
    for i,j,k,l in product(range(M),repeat=4):
        entries.append(str(a*(i==j and k==l)+b*(i==l and j==k)+b*extra*(i==k and j==l)))
    print("moment",["complex","real"][extra],hashlib.sha256('|'.join(entries).encode()).hexdigest())

    kept=[]
    for i,j,k,l in product(range(2),repeat=4):
        val=b*(i==j and k==l)+(a/2)*(i==k and j==l)+(b/2)*extra*(i==l and j==k)
        kept.append(str(val))
    print("kept",["complex","real"][extra],hashlib.sha256('|'.join(kept).encode()).hexdigest())

def tail_bound():
    # Bound the modulus using 2 exp(-2k sqrt(z/n)) at every active scale.
    # This independent test never evaluates a Chebyshev polynomial.
    getcontext().prec=60
    n,m=81,3
    degree=m
    scales=[]
    while m*(2**len(scales))<n:
        u=m*(2**len(scales))
        num=25*m*m*n
        k=math.isqrt(num//u)
        k+=int(k*k*u<num)
        degree+=k
        scales.append((u,k))
    for i in range(m+1,n+1):
        bound=Decimal(math.prod(range(i-m,i)))/math.factorial(m)
        for u,k in scales:
            if u<=i:
                bound*=2*(-2*k*(Decimal(u)/n).sqrt()).exp()
        assert bound<Decimal('0.00001')
    print("filter",degree,1,"tail<1/100000")

flags_by_moments()
type_by_stabilizer()
xor_change_of_coordinates()
tensor_formula(0)
tensor_formula(1)
tail_bound()

