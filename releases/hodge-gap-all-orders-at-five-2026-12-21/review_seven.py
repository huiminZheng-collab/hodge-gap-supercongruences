"""Independent mixed-gap seven check via truncation values and a lattice."""
if not __debug__:
    raise RuntimeError("Run without Python optimization or use replay.py")

from math import gcd,prod
from itertools import product
from sympy import Matrix, diag
from sympy.matrices.normalforms import hermite_normal_form

M=5**25
def unit(x):
    while x%5==0:
        x//=5
    return x

def table(m):
    a=[1]
    r=[i for i in range(1,m) if gcd(m,i)==1]
    for i in range(3400):
        y=prod(unit(m*i+j) for j in r)
        v=pow(unit(m*(i+1)),-len(r),M)
        a.append(a[-1]*v*y%M)
    return a

A=[table(m) for m in (2,3,4)]

def orbit_values(s,z):
    for digits in product(range(2),repeat=s):
        N=5**s*z+sum(5**j*x for j,x in enumerate(digits))
        r=[a[N]*pow(a[z],-1,M)%M for a in A]
        t=pow(r[2],-1,M)
        yield (pow(r[0]*t,5,M),pow(r[2],500,M),pow(r[1]*t,25,M))

def evals(s,z,h,n,b):
    return sum(pow(x,1+5*h,M)*pow(y,n,M)*pow(t,b,M) for x,y,t in obs[s,z])%M

def test(O,e,D,N):
    d=(max(D)-1)//(e+3)
    mon=[v for v in product(range(d+1),repeat=3) if sum(v)<=d]
    nodes=[tuple(v+1 for v in x) for x in mon]
    def col(x):
        return [prod(v**i for v,i in zip(x,idx)) for idx in mon]
    mat=Matrix([col(x) for x in nodes])
    assert int(mat.det())%5
    inv=mat.inv_mod(M)
    data=[]
    for x in nodes:
        t=tuple(a+5**e*j for a,j in zip(O,x))
        vals=[]
        prev=[1]*N
        for s,dg in enumerate(D,1):
            u=pow(evals(s,0,*t),-1,M)
            f=[evals(s,z,*t)*u%M for z in range(1,N+1)]
            vals.extend((a-b)%M for a,b in zip(f,prev))
            prev=f
        data.append(vals)
    C=(inv*Matrix(data)).T%M
    assert len(D)*N==C.rows
    L=(5*C[:,1:]).row_join(diag(*[5**j for j in D for _ in range(N)]))
    H=hermite_normal_form(L)
    Z=H.inv()*C
    B=[]
    for x in product(range(5),repeat=3):
        if all(z.q==1 for z in Z*Matrix(col(x))):
            B.append(x)
    return B

N=5
obs={(s,z):list(orbit_values(s,z)) for s in range(1,5) for z in range(N+1)}
O=(0,0,0)
for e in range(7):
    D=[6,11]+([18] if e>=2 else [])+([25] if e>=6 else [])
    B=test(O,e,D,N)
    print(e,O,D,len(B),B[:4])
    assert B==([((4 if e<4 else 3),0,0)] if e<6 else [])
    if len(B)!=1:break
    O=tuple(x+5**e*i for x,i in zip(O,B[0]))
