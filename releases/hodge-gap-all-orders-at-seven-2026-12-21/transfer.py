if not __debug__:
    raise RuntimeError("Enable assertions, or use replay.py")

from first import *
from functools import cache
N=12
M=7**6
L=18
ONE=(1,)+(0,)*(N-1)

def step(f,a,b,mod):
    inv=pow(b,-1,mod)
    g=[]
    s=0
    for c in f:
        g.append((a*c+s)*inv%mod)
        s=c-g[-1]
    return tuple(g)

def solve7(A,M):
    n=len(A)
    C=list(range(n))
    for k in range(n):
        while True:
            hit=next(((i,j) for i in range(k,n) for j in range(k,n) if A[i][j]%7),None)
            if hit:break
            assert M>7
            for i in range(k,n):
                assert all(x%7==0 for x in A[i])
                A[i]=[x//7 for x in A[i]]
            M//=7
        i,j=hit
        A[k],A[i]=A[i],A[k]
        C[k],C[j]=C[j],C[k]
        for r in A:r[k],r[j]=r[j],r[k]
        a=pow(A[k][k],-1,M)
        A[k]=[x*a%M for x in A[k]]
        for i in range(n):
            if i!=k:A[i]=[(x-A[i][k]*y)%M for x,y in zip(A[i],A[k])]
    return [A[C.index(j)][-1]%M for j in range(n)],M

@cache
def wt(m):
    mod=7**(L+1)
    A=orb(m,mod)
    R=(1,)+(0,)*(L-1)
    for a in A:
        for b,c in enumerate([a+j for j in range(7) if (a+j)%7],1):
            R=step(R,c,b,mod)
    S=[r*7**i%mod for i,r in enumerate(R)]
    A0=[[((comb(j,i) if j>=i else 0)-(S[i-j] if i>=j else 0))%mod
         for j in range(1,L+1)]+[(S[i]-(i==0))%mod] for i in range(L)]
    x,prec=solve7(A0,mod)
    assert prec>=M*7**(N-1)
    f=(1,)+tuple(c//7**j%M for j,c in enumerate(x[:N-1],1))
    out=[f]
    for b in range(1,7):
        for a in A:f=step(f,a+b-1,b,M)
        out.append(f)
    return tuple(out)

def mul(f,g):
    return tuple(sum(x*y for x,y in zip(f,g[i::-1]))%M for i in range(N))

@cache
def power(m,n,b):
    if n==0:return ONE
    if n==1:return wt(m)[b]
    return mul(power(m,n//2,b),power(m,n-n//2,b))

def matrix(ms,vals,nd=2):
    U=[[0]*N for _ in range(N)]
    for b in range(nd):
        w=ONE
        for m in ms:w=mul(w,wt(m)[b])
        for m,v in enumerate(vals,2):w=mul(w,power(m,v,b))
        for j in range(N):
            for i,x in enumerate(w):U[i][j]+=x
            w=tuple((b*x+y)%M for x,y in zip(w,(0,)+w))
    return [[x%M for x in r] for r in U]

def mv(A,f):
    return [sum(x*y for x,y in zip(r,f)) for r in A]

def char(A):
    if not A:return [1]
    x=A[0][1:]
    y=[r[0] for r in A[1:]]
    B=[r[1:] for r in A[1:]]
    c=char(B)
    h=[1,-A[0][0]]
    for i in range(len(B)):
        h.append(-sum(a*b for a,b in zip(x,y)))
        y=mv(B,y)
    return [sum(a*b for a,b in zip(c,h[j::-1])) for j in range(len(A)+1)]

def principal(U):
    A=[[x*7**i for x in r] for i,r in enumerate(U)]
    raw=[(-1)**n*c//7**comb(n,2) for n,c in enumerate(char(A))]
    gamma=1
    for _ in range(7):
        gi=pow(gamma,-1,M)
        c=[0]*len(raw)
        for i in range(len(c)-2,-1,-1):
            c[i]=(raw[i+1]-7**(i+1)*c[i+1])*gi%M
        gamma=gamma*c[0]%M
    assert c[0]==1
    return c,gamma

def val(c):
    if not c:return 99
    n=0
    while not c%7:c//=7;n+=1
    return n

def deltas(U,n=3):
    f=[1]+[0]*(N-1)
    out=[]
    for i in range(n):
        g=[7**i*x for i,x in enumerate(mv(U,f))]
        v=pow(g[0],-1,7**20)
        g=[x*v%7**20 for x in g]
        out.append([(y-x)%7**20 for x,y in zip(f,g)])
        f=g
    return out

def lift(ms,z,delta,h=3):
    T,U,K,d,e=z[:5]
    D=7**(h-2)
    i,j,k,r,s=delta
    return adjust(ms,7*(T+D*i),7*(U+D*j),7*(K+D*k),d+D*r,e+D*s,7**h)

def sample(ms,z,delta,h=3):
    vals=lift(ms,z,delta,h)
    U=matrix(ms,vals)
    c,gamma=principal(U)
    d=deltas(U)
    return U,c,d

zero=(0,)*5
unit=[tuple(int(i==j) for i in range(5)) for j in range(5)]

def center(U):
    lam=[1]+[0]*(N-1)
    for l in range(7):
        lam=mv(list(zip(*U)),[x*7**i for i,x in enumerate(lam)])
        lam=[x*pow(lam[0],-1,M)%M for x in lam]
    return [[(y-x*r[0])%M for y,x in zip(r,lam)] for r in U]

def elim(U):
    D=center(U)
    return [[(x-r[1]*pow(D[4][1],-1,M)*y)%M for x,y in zip(r,D[4])] for r in D]

def affine(data):
    b=data(zero)
    A=[[ (a-x)%7 for a,x in zip(data(v),b)] for v in unit]
    return [list(y)+[-x] for x,y in zip(b,zip(*A))]

def stage3(ms,z):
    def data(v):
        U,c,d=sample(ms,z,v)
        return [d[1][1]//7**4%7]+[x//49%7 for x in c[3:7]]
    return affine(data)

if __name__=='__main__':
    for m in range(2,7):
        print(m,wt(m)[0][:4])
    for ms in TYPES:
        for z in first(ms):
            U,c,d=sample(ms,z,zero)
            print(ms,z[5], [val(x) for x in c[1:8]], [min(map(val,x)) for x in d])
