"""Direct finite enumerations. Run with python -I -B enumerate_checks.py."""
from fractions import Fraction as F
from itertools import permutations, product
from collections import defaultdict
from hashlib import sha256
from math import factorial, comb, ceil, sqrt

def record_experiment():
    joint = None
    for j in range(1, 5):
        a = F(j,20)
        b = a + F(1,4)
        r = (b*b - F(1,16))/(b*b-a*a)
        out = [F(0)]*4
        charges = [F(0)]*2
        for radius, weight in [(a,r),(b,1-r)]:
            for sign in [-1,1]:
                u = F(1,2) + sign*radius
                p = F(1,2) + u/16
                for left, right in product(range(2),repeat=2):
                    value = weight/2 * (p if left else 1-p) * (p if right else 1-p)
                    out[left*2+right] += value
                    charges[0] += value*left*(1+right)/3
                    charges[1] += value*(F(1,4)+u/32+u/96+u*u/768)
        assert charges[0] == charges[1] and sum(out) == 1
        if joint is not None:
            assert joint == out
        joint = out
    print('flags', *joint, 'bilinear', charges[0])

def kraus_columns():
    # Five original slots with three ones. Three data and two remainder slots.
    data = [(bits,F(k,10)) for k,bits in enumerate(['001','011','101','111'],1)]
    inners = [(0,1,2),(2,0,1),(1,2,0)]
    cols = sorted(set(map(''.join,permutations('11100'))))
    def perm(s,pi):
        return ''.join(s[j] for j in pi)
    norms = defaultdict(F)
    outer_probs = []
    for outer in permutations(range(5)):
        table = {}
        for j,inner in enumerate(inners):
            for z,p in data:
                extra = 3 - z.count('1')
                rest = '1'*extra + '0'*(2-extra)
                col = perm(perm(z,inner)+rest,outer)
                key = (j,z)
                assert key not in table and col in cols
                table[key] = col
                norms[col] += p*len(cols)/(factorial(5)*len(inners))
        outer_probs.append(sum(p/(factorial(5)*len(inners)) for z,p in data for inner in inners))
    assert all(v == 1 for v in norms.values())
    assert len(set(outer_probs)) == 1 and sum(outer_probs) == 1
    print('columns', len(cols), 'norm2', min(norms.values()),'outcome',outer_probs[0])

def coherent_bits():
    # Branch amplitudes in common units. U and R=(r,s) uniform, F=U xor r xor s.
    for result, m1, m2 in product(range(2),repeat=3):
        state = defaultdict(int)
        for u,r,s,bell in product(range(2),repeat=4):
            if (bell^r) != result:
                continue
            f = u^r^s
            b_r = bell^result
            b_s = f^u^b_r
            ph = (-1)**(m1*r+m2*s)
            correction = (-1)**(m1*b_r+m2*b_s)
            residual = b_r^f^u^b_s
            state[u,u,s,b_s,f,f,residual] += ph * correction
        target = {(u,u,s,s,f,f,0) for u,s,f in product([0,1],repeat=3)}
        assert set(state) == target
        fidelity = F(sum(state.values())**2,len(target)*sum(t*t for t in state.values()))
        assert fidelity == 1
    print('coherent',len(state),'fidelity2',fidelity)

def moments(real):
    # D=L=2. Enumerate all grid permutations and all phase lists using exact Gaussian units.
    coordinate = defaultdict(F)
    flat = defaultdict(int)
    imag = defaultdict(int)
    branch = F(1+int(real),4+1+int(real))
    units = (1,-1) if real else (1,-1,1j,-1j)
    for grid in permutations(range(4)):
        for c in range(2):
            diag = [grid[c], grid[c+2]]
            for i,j in product(diag,repeat=2):
                coordinate[i,i,j,j] += branch/48*4
        for phases in product(units,repeat=4):
            rows = [grid[:2],grid[2:]]
            B = {(i,j):phases[i]*phases[j].conjugate() for row in rows for i,j in product(row,repeat=2)}
            for (i,j),a in B.items():
                for (u,v),b in B.items():
                    flat[i,j,u,v] += int((a*b).real)
                    imag[i,j,u,v] += int((a*b).imag)
    assert all(v==0 for v in imag.values())
    flat_scale=(1-branch)/(24*len(units)**4)
    table = {}
    for i,j,u,v in product(range(4),repeat=4):
        key=i,j,u,v
        table[key]=coordinate[key]+flat_scale*flat[key]
    digest=sha256('|'.join(str(table[x]) for x in sorted(table)).encode()).hexdigest()
    print('moment', 'real' if real else 'complex', digest)
    # Average the kernel retaining the two-dimensional output and a mixed input bit.
    # The input indices are (i,t), with i the purifying system.
    kernel=[]
    for i,j,u,v in product(range(2),repeat=4):
        value=sum(table[2*u+r,2*i+t,2*j+t,2*v+r] for t,r in product(range(2),repeat=2))/4
        kernel.append(str(value))
    print('kept', 'real' if real else 'complex', sha256('|'.join(kernel).encode()).hexdigest())

def filter_test():
    n,m = 81,3
    def cheb(t,k):
        a,b=F(1),t
        for _ in range(k):
            a,b=b,2*t*b-a
        return a
    f=[F((-1)**m*comb(x-1,m)) if x>m else F(int(x==0)) for x in range(n+1)]
    z=m
    degree=m
    while z<n:
        k=ceil(5*m*sqrt(n/z))
        degree+=k
        norm=cheb(F(n+z,n-z),k)
        for x in range(n+1):
            f[x]*=cheb(F(n+z-2*x,n-z),k)/norm
        z*=2
    assert f[0]==1 and max(map(abs,f[1:])) < F(1,100000)
    print('filter', degree, f[0], 'tail<1/100000')

record_experiment()
kraus_columns()
coherent_bits()
moments(False)
moments(True)
filter_test()

