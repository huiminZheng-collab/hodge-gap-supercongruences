"""Independent audit at a=1. No imports from the target package.

Use unscaled p-adic prefix products, all digits, real high lifts, and Newton
traces of an integer matrix in place of Pochhammer interpolation and subsets.
"""
if not __debug__:
    raise RuntimeError("Run without Python optimization or use replay.py")

from collections import Counter
from functools import cache
from itertools import product
from math import comb,gcd

M=625
N=8
BASE={}

def mul(f,g):
    return tuple(sum(f[j]*g[i-j] for j in range(i+1))%M for i in range(N+1))


def powser(v,n):
    if n<0:
        raise ValueError(n)
    acc=(1,)+(0,)*N
    while n:
        if n&1:
            acc=mul(acc,v)
        n//=2
        if n:
            v=mul(v,v)
    return acc


def orbit(m):
    return [j*pow(m,-1,3125)%3125 for j in range(1,m) if gcd(j,m)==1]


@cache
def digits(m):
    A=orbit(m)
    w=[1]+[0]*N
    for a in A:
        for j in range(1,a):
            if j%5:
                z=pow(j,-1,M)
                for i in range(N,0,-1):
                    w[i]=(w[i]+z*w[i-1])%M
    l=[tuple(w)]
    for b in range(4):
        for a in A:
            y=pow(1+b,-1,M)
            # multiply by (a+b+X)/(1+b+X).
            v=0
            for i,f in enumerate(w):
                v,w[i]=f,((a+b)*f+v-(w[i-1] if i else 0))*y%M
        l.append(tuple(w))
    return tuple(l)


@cache
def orbit_power(m,n):
    return [powser(v,n) for v in digits(m)]


@cache
def unhalved(m,u,w):
    return [mul(x,mul(y,z)) for x,y,z in zip(digits(m),orbit_power(3,u),orbit_power(4,w))]


@cache
def shifted(b,n):
    return [[(comb(j,i)*b**(j-i) if i<=j else 0) for i in range(n+1)] for j in range(n+1)]


def matrix(m,t,k,u,n=8):
    a,b=BASE[m]
    assert t>=a+u and k>=b and 2+2*t+k>50
    W=[mul(x,y) for x,y in zip(unhalved(m,u,t-a-u),orbit_power(2,k-b))]
    U=[[0]*(n+1) for _ in range(n+1)]
    for b,w in enumerate(W):
        if any(w):
            for j,s in enumerate(shifted(b,n)):
                for i in range(n+1):
                    U[i][j]+=sum(w[i-r]*s[r] for r in range(min(i,j)+1))
    q=[r[0]%M for r in U]
    # Start at a different integral functional.
    lam=[1]*(n+1)
    for _ in range(6):
        vec=[sum(lam[i]*5**i*col[i] for i in range(4))%M for col in zip(*U)]
        inv=pow(vec[0],-1,M)
        lam=[x*inv%M for x in vec]
    D=[[(y-x*l)%M for y,l in zip(r,lam)] for x,r in zip(q,U)]
    return q,D


def rank(A):
    M0=[[x%5 for x in r] for r in A]
    if not M0:
        return 0
    i=0
    for j in range(len(M0[0])):
        l=next((l for l in range(i,len(M0)) if M0[l][j]),None)
        if l is None:
            continue
        M0[i],M0[l]=M0[l],M0[i]
        for l in range(i+1,len(M0)):
            x=M0[l][j]
            y=M0[i][j]
            M0[l]=[(y*z-x*v)%5 for z,v in zip(M0[l],M0[i])]
        i+=1
    return i


def full(D,i):
    return rank([r[1:i] for r in D[3:i+1]])==i-2


def minor(D,i):
    return rank([r[1:i+1] for r in D[1:i+1]])==i


def newton(D):
    A=[[5**i*x for x in row[1:]] for i,row in enumerate(D) if i]
    B=A
    tr=[None]
    E=[1]
    L=[None]
    for j in range(1,6):
        if j>1:
            B=[[sum(x*y for x,y in zip(u,v)) for v in zip(*A)] for u in B]
        tr.append(sum(r[i] for i,r in enumerate(B)))
        value=sum((-1)**(k-1)*E[j-k]*tr[k] for k in range(1,j+1))
        assert value%j==0
        E.append(value//j)
        weight=5**(j*(j+1)//2)
        assert E[-1]%weight==0
        L.append(E[-1]//weight%625)
    return L

def residues():
    for m in range(6,158):
        if m%5:
            R=[x%5 for x in orbit(m)]
            if R.count(0)==1:
                BASE[m]=(R.count(4),R.count(3))
    print("orbits",BASE)


def sbranch(t,h,q,D):
    def v1(y):
        return y%5==0 and y%25!=0
    for i in range(1,7):
        if i>=3 and not full(D,i):
            break
        if not minor(D,i):
            continue
        if any(q[j]%5**min(i+1-j,2 if j<=4 else 1) for j in range(1,i+1)):
            return "m"+str(i)
        if i==2 and D[1][1]%5==0:
            if (D[1][2]*(q[2]//5)+D[1][3]*q[3])%5:
                return "next"
    if t==0:
        if h%20 in (5,17):
            assert q[1]%5 and D[1][2]%5==0 and v1(D[1][1]) and (D[1][1]+5*D[2][2])%25
            return "z1"
        if h==22:
            assert D[1][1]%5 and v1(q[1]) and not q[2]%5
            return "z1"
        assert h in (24,44)
        assert D[1][1]*D[2][2]%5 and D[2][1]%5==0
        assert q[1]%25==q[3]%5==0 and v1(q[2])
        return "z2"
    if t==1 and h%20==3:
        assert [x%5 for x in q[1:4]]==[0,2,0]
        assert [[x%5 for x in row[1:5]] for row in D[1:5]]==[[2,1,1,1],[2,1,3,3],[0]*4,[0]*4]
        if (D[1][1]*(q[1]//5)+D[1][2]*q[2])%5:
            return "first"
        assert v1(D[3][1]) and v1(D[1][1]*D[2][2]-D[2][1]*D[1][2])
        return "second"
    assert t==5 and h%20==5
    assert [x%5 for x in q[1:4]]==[4,1,4]
    assert [[x%5 for x in row[1:5]] for row in D[1:5]]==[[0,4,4,4],[0,0,3,2],[0,0,0,2],[0]*4]
    assert D[5][1]%5==0
    for i in [2,3]:
        if v1(D[i][1]):
            return "det"+str(i)
    assert v1(D[3][2]) and v1(D[4][1])
    return "det4"


def small():
    cols="m1 m2 next m3 m4 m5 m6 z1 z2 first second det2 det3 det4".split()
    print("t",*cols)
    total=0
    for t in range(10):
        avoid=Counter()
        for m,(a,b) in BASE.items():
            for u in range(t-a+1):
                for h in range(100):
                    # Use a genuine large half count at a different representative.
                    q,D=matrix(m,t,h+200,u,n=6)
                    avoid[sbranch(t,h,q,D)]+=1
        print(t,*(avoid[c] for c in cols))
        total+=sum(avoid.values())
    assert total==35300


def periodic():
    counts=Counter()
    out=[]
    for t,k in product(range(20),repeat=2):
        q,D=matrix(6,t+40,k+40,0,n=4)
        for j in range(1,5):
            if j>=3 and not full(D,j):
                break
            if minor(D,j) and any(x%5 for x in q[1:j+1]):
                counts[j]+=1
                break
        else:
            assert (t+k)%4==2 and (t%5,k%5) in ((2,3),(0,0))
            out.append((t,k))
            continue
        if j>=3 and not full(D,j):
            assert (t+k)%4==2 and (t%5,k%5) in ((2,3),(0,0))
            out.append((t,k))
    print("initial exclusions",dict(counts),"remaining",out)
    assert sum(counts.values())==392 and len(out)==8


def large():
    for m in BASE:
        for tp,kp in [(2,3),(0,0)]:
            P=[(tp,kp,0)]
            for j in range(1,2 if tp else 4):
                cells=[]
                for T,K,U in P:
                    for x,y,z in product(range(5),repeat=3):
                        t=T+x*5**j
                        k=K+y*5**j
                        u=U+z*5**(j-1)
                        # Restore the phase by changing t instead of changing k.
                        tt=t+((2-k-t)%4+4)*5**(j+1)
                        kk=k+4*5**(j+1)
                        q,D=matrix(m,tt,kk,u)
                        if tp:
                            assert minor(D,2) and all(full(D,n) for n in range(3,7))
                            assert q[3]%5==2 and [x%5 for x in D[1][1:4]]==[0,4,4]
                            if minor(D,6) or q[1]%25 or q[2]%25!=15:
                                continue
                            c=newton(D)
                            assert c[4]%25 or c[5]%25
                            print("I",m,(t,k,u),(c[4]%25,c[5]%25))
                        else:
                            assert [x%5 for x in (q[1],q[2],D[1][1],D[1][2],D[2][1],D[2][2])]==[4,1,0,4,0,0]
                            c=newton(D)
                            if j==1:
                                if c[2]%25 or c[3]%25 or D[1][1]//5%5 not in (0,4):
                                    continue
                                assert D[3][2]%5==D[4][2]%5==0 and D[3][2]%25
                                print("II",m,(t,k,u,D[1][1]//5%5,D[3][2]//5%5,c[4]%25))
                                if D[1][1]//5%5==4:
                                    assert (t,k,c[4]%25)==(5,10,20)
                                    continue
                                assert (t,k,c[4]%25)==(0,0,0)
                            else:
                                if any(c[i]%5**(j+1) for i in (2,3,4)):
                                    continue
                                if j==3:
                                    assert c[5]
                                    print("II last",m,(t,k,u),c[5])
                        cells.append((t,k,u))
                assert len(cells)==1
                P=cells


if __name__=="__main__":
    residues()
    periodic()
    large()
    small()
