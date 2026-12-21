"""One deletion at 5 with t>=10. All tests use ordinary z-coordinates."""
if not __debug__:
    raise RuntimeError("Run without Python optimization or use replay.py")

from transfer_check import digits,power,mul,shift
from itertools import product,permutations,combinations
from collections import Counter
from functools import lru_cache
from math import gcd
from five_rows import rank,minor,rows

def types(m):
    R=[j*pow(m,-1,5)%5 for j in range(1,m) if gcd(j,m)==1]
    return R.count(0),R.count(4),R.count(3)
BASE={m:types(m)[1:] for m in range(6,129) if m%5 and types(m)[0]==1}

def matrix(N,W,n=None):
    n=n or N
    M=5**N
    U=[[0]*n for _ in range(n)]
    for x,w in enumerate(W):
        for i,row in enumerate(shift(5,N,x)[:n]):
            for j,a in row:
                if j<n:
                    for ell in range(i,n):
                        U[ell][j]+=a*w[ell-i]
    return [[y%M for y in r] for r in U]
def center(N,U,h=None):
    h=h or N
    m=5**N
    lam=[int(j==0) for j in range(len(U))]
    for _ in range(h):
        lam=[sum(x*y for x,y in zip(lam,c))%m for c in zip(*U)]
        lam=[x*pow(lam[0],-1,m)%m for x in lam]
    D=[[((y-lam[j]*r[0])%m)//5**i for j,y in enumerate(r)] for i,r in enumerate(U)]
    return D

@lru_cache(None)
def dweight(N,m,b,n):
    assert n>=0
    return power(digits(5,N,m)[b],n,5**N)
def short(N,m,k,u,v):
    R=[]
    for b,w in enumerate(digits(5,N,m)):
        if b<2:
            for d,e in [(2,k),(3,u),(4,v)]:
                if e:w=mul(w,dweight(N,d,b,e),5**N)
            R.append(w)
    return R
@lru_cache(None)
def perms(i):
    return [(ind,(-1)**sum(1 for j in range(i) for k in range(j) if ind[k]>ind[j])) for ind in permutations(range(i))]
@lru_cache(None)
def choices(i,maxcost):
    low=i*(i+1)//2
    return [(ind,5**(sum(ind)-low)) for ind in combinations(range(1,i+maxcost),i) if sum(ind)<low+maxcost]
def coeff(D,i,h):
    """Signed positive principal sum divided by 5^H_i, modulo 5^h."""
    total=0
    for a,w in choices(i,h):
        det=0
        for perm,sign in perms(i):
            z=sign
            for j,b in enumerate(a):z*=D[b][a[perm[j]]]
            det+=z
        total+=w*det
    return total%5**h

assert sorted(BASE)==[6,7,8,9,12,14,18,24]
assert all(sum(1 for i in range(1,m//5+1) if gcd(i,m)==1)>1 for m in range(129,4096) if m%5)

def data(m,t,k,u):
    t0,k0=BASE[m]
    assert t>=10 and k>=k0 and 0<=u<=t-t0
    U=matrix(13,short(13,m,k-k0,u,t-t0-u)[:2],9)
    D=center(13,U,4)
    q=[r[0]//5**i%625 for i,r in enumerate(U)]
    return q,D

def full(D,j):
    return all(rank([r[1:n] for r in D[3:n+1]])==n-2 for n in range(3,j+1))

def first():
    counts=Counter()
    for t,k in product(range(10,30),range(20)):
        D=rows(1,t,k,4)
        for j in range(1,5):
            if minor(D,j) and full(D,j) and any(r[0] for r in D[1:j+1]):
                counts[j]+=1
                break
        else:
            assert (t+k)%4==2 and (t%5,k%5) in [(0,0),(2,3)]
            counts['I' if t%5 else 'II']+=1
    print('initial',dict(counts))

def lifts(cell,h):
    t,k,u=cell
    for i,j,l in product(range(5),repeat=3):
        T=t+5**h*i
        K=k+5**h*j
        K+=5**(h+1)*((2-T-K)%4)
        yield T+4*5**(h+1),K,u+5**(h-1)*l

def case_I(m):
    cells=[]
    for t,k,u in lifts((12,3,0),1):
        q,D=data(m,t,k,u)
        A=[[z%5 for z in r] for r in D]
        assert minor(A,2) and full(A,6)
        assert q[3]%5==2 and A[1][1]==0 and A[1][2]==A[1][3]==4
        if minor(A,6):continue
        if q[1]%25 or q[2]%25!=15:continue
        c4,c5=coeff(D,4,2),coeff(D,5,2)
        assert c4 or c5
        cells.append((t%25,k%25,u,c4,c5))
    assert len(cells)==1
    print('I',m,cells[0])

def case_II(m):
    cells=[]
    for t,k,u in lifts((10,5,0),1):
        q,D=data(m,t,k,u)
        assert (q[1]%5,q[2]%5,D[1][1]%5,D[1][2]%5,D[2][1]%5,D[2][2]%5)==(4,1,0,4,0,0)
        if coeff(D,2,2) or coeff(D,3,2):continue
        x=D[1][1]//5%5
        if x not in (0,4):continue
        assert D[3][2]%5==D[4][2]%5==0 and D[3][2]//5%5
        cells.append((t%25,k%25,u,x,D[3][2]//5%5,coeff(D,4,2)))
    assert [(t,k,x,z) for t,k,u,x,g,z in sorted(cells)]==[(0,0,0,0),(5,10,4,20)]
    print('II',m,sorted(cells))
    P=[(25,25,sorted(cells)[0][2])]
    for h in [2,3]:
        found=[]
        for old in P:
            for cell in lifts(old,h):
                q,D=data(m,*cell)
                if any(coeff(D,i,h+1) for i in (2,3,4)):continue
                found.append(cell)
        assert len(found)==1
        P=found
    t,k,u=P[0]
    q,D=data(m,t,k,u)
    c5=coeff(D,5,4)
    assert c5
    print('II last',m,(t%625,k%625,u%125),c5)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    first()
    for m in BASE:case_I(m)
    for m in BASE:case_II(m)
