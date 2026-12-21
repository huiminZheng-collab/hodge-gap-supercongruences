"""Real digit transfer, finite slope quotient and a twisted column normal form.
Python >= 3.10, standard library only. Rows indexed from zero. No float arithmetic.
"""
from functools import lru_cache
from fractions import Fraction
from math import factorial, comb, gcd, prod
from itertools import product

def need(test,*args):
    if not test: raise ArithmeticError(args)

def val(p,a):
    if not a:return 1<<20
    s=0
    while a%p==0:a//=p;s+=1
    return s
def identity(n):return [[int(i==j) for j in range(n)] for i in range(n)]
def zero(m,n):return [[0]*n for i in range(m)]
def add(A,B,M,s=1):return [[(a+s*b)%M for a,b in zip(r,t)] for r,t in zip(A,B)]
def mul(A,B,M):
    cols=list(zip(*B))
    return [[sum(a*b for a,b in zip(r,c))%M for c in cols] for r in A]
def inverse(A,M):
    n=len(A);R=[r+t for r,t in zip(A,identity(n))]
    for i in range(n):
        k=next(j for j in range(i,n) if gcd(R[j][i],M)==1)
        R[k],R[i]=R[i],R[k]
        t=pow(R[i][i],-1,M)
        R[i]=[t*a%M for a in R[i]]
        for j in range(n):
            if i==j:continue
            x=R[j][i]; R[j]=[(b-x*a)%M for a,b in zip(R[i],R[j])]
    return [r[n:] for r in R]
def theta(A,p,M):
    need(not any(r[j]%M for i,r in enumerate(A) for j in range(i)))
    return [[(x*p**(j-i))%M if j>=i else 0 for j,x in enumerate(r)] for i,r in enumerate(A)]

@lru_cache(None)
def samples(p,L,m):
    """Φ_{m,b}(pt)=A_m(pt+b)/A_m(t), t=0..L-1, all digits b."""
    J=[a for a in range(1,m) if gcd(m,a)==1]
    R=[Fraction(1)]
    for t in range(p*L-1):R.append(R[-1]*Fraction(prod(a+m*t for a in J),(m*(t+1))**len(J)))
    Q=p**L
    def red(f):
        need(f.denominator%p,m,f)
        return f.numerator*pow(f.denominator,-1,Q)%Q
    return [[red(R[p*t+b]/R[t]) for b in range(p)] for t in range(L)]

@lru_cache(None)
def lagrange(L):
    """Matrix of Lagrange interpolation scaled by (L-1)!."""
    result=zero(L,L)
    for j in range(L):
        u=[(-1)**(L-1-j)*comb(L-1,j)]
        for i in range(L):
            if i!=j:u=[a-i*b for a,b in zip([0]+u,u+[0])]
        for i,c in enumerate(u):result[i][j]=c
    return result

def norm_u(p,k,N,orbit,extra=0):
    """Raw U with row i divided by p^min(i,k-1), truncated for precision N."""
    L=n=k+N-1+extra
    while L-val(p,factorial(L-1))<n:L+=1
    Q=p**L;M=p**N
    weights=[[1]*p for _ in range(L)]
    for m,c in orbit:
        need(c>=0 and m%p,m,c)
        S=samples(p,L,m)
        for t,b in product(range(L),range(p)):
            weights[t][b]=weights[t][b]*pow(S[t][b],c,Q)%Q
    V=[[sum(weights[t][b]*pow(p*t+b,j,Q) for b in range(p))%Q for j in range(n)] for t in range(L)]
    C=mul(lagrange(L)[:n],V,Q)
    h=factorial(L-1)
    q=p**val(p,h)
    u=pow(h//q,-1,M)
    for i in range(n):
        w=q*p**min(k-1,i)
        need(all(a%w==0 for a in C[i]),p,k,N,orbit,i)
        C[i]=[(a//w)*u%M for a in C[i]]
    return C

def compressed(V,p,k,N):
    n=len(V);M=p**N
    A=[r[:k] for r in V[:k]];C=[r[k:] for r in V[:k]]
    W=V[k:]
    Ai=inverse(A,M)
    H=zero(k,n-k)
    def feed(H):
        if n==k:return A,C
        J=mul(H,W,M)
        T=[[p**(k-1-i)*x%M for x in r] for i,r in enumerate(J)]
        return add(A,[r[:k] for r in T],M),add(C,[r[k:] for r in T],M)
    for count in range(N+1):
        D,Y=feed(H)
        E=mul(Ai,add(Y,mul(add(D,A,M,-1),H,M),M,-1),M)
        if E==H:
            need(mul(D,H,M)==Y)
            return D
        H=E
    raise ValueError('no contraction')

def echelon(A,p,M,sigma=None):
    n=len(A)
    W=identity(n)
    V=[[a%M for a in r] for r in A]
    order=[]
    for j in range(n):
        if sigma is None:
            P=[i for i in range(n) if V[i][j]%p]
            if not P:return None
            h=P[0]
        else:h=sigma[j]
        order.append(h)
        c=pow(V[h][j],-1,M)
        for t in range(j+1,n):
            b=c*V[h][t]%M
            for r in V+W:r[t]=(r[t]-b*r[j])%M
    need(V==mul(A,W,M))
    return W,tuple(order),V

def form(D,p,N):
    M=p**N
    P=identity(len(D));sigma=None
    for count in range(N+1):
        A=mul(theta(inverse(P,M),p,M),D,M)
        Q,sigma,F=echelon(A,p,M,sigma)
        if P==Q:
            need(mul(D,P,M)==mul(theta(P,p,M),F,M))
            return sigma,P,F
        P=Q
    raise ValueError('no contraction')

def blocks(F,p,N):
    n=len(F);L=list(range(n))
    for i in range(n):
        for j in range(i):
            if (F[i][j] or F[j][i]) and L[i]!=L[j]:
                t=L[i];u=L[j];L=[u if a==t else a for a in L]
    return tuple(tuple(i for i,c in enumerate(L) if c==a) for a in sorted(set(L)))

def evaluate(p,k,N,orbit,extra=0):
    V=norm_u(p,k,N,orbit,extra)
    if not echelon([r[:k] for r in V[:k]],p,p):return None
    D=compressed(V,p,k,N)
    sigma,P,F=form(D,p,N)
    return D,sigma,P,F

def cond(p,C):
    D,sigma,P,F=C
    return sigma,tuple(blocks([[a%p**i for a in r] for r in F],p,i) for i in (1,2,3,4))

if __name__=='__main__':
    for p in [5,7,11,13]:
        for k in [3,4,5]:
            for orbit in [[(2,16)],[(2,20),(3,20)],[(2,10),(3,1),(4,9)],[(2,20),(4,20)]]:
                C=evaluate(p,k,4,orbit)
                if C:
                    need(C==evaluate(p,k,4,orbit,extra=2))
                    print(p,k,orbit,cond(p,C))
