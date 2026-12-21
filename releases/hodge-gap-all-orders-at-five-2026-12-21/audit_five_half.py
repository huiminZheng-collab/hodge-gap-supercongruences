"""Audit two stages of the all-half proof on centered matrices."""
if not __debug__:
    raise RuntimeError("Run without Python optimization or use replay.py")

from transfer_check import digits, mul, power
from math import comb

p=5
D=16
M=p**D
I=tuple(range(0,D,2))
L=I[1:]
L2=L[1:]
quarter=pow(4,-1,M)

def centered(f):
    return tuple(sum(c*comb(j,i)*(-quarter)**(j-i)
                     for j,c in enumerate(f) if j>=i)%M for i in I)

# Work first with full digit weights, including the two carry digits.
weights0=digits(p,D,2)
basis={j:tuple(tuple(comb(j,i)*p**i*(b+quarter)**(j-i)%M if i<=j else 0
                    for i in range(D)) for b in range(p)) for j in I}


def op(d):
    W=[power(f,d,M) for f in weights0]
    C={}
    for j in I:
        a=tuple(sum(c)%M for c in zip(*(mul(f,g,M) for f,g in zip(W,basis[j]))))
        for i,x in zip(I,centered(a)):
            assert x%p**i==0
            C[i,j]=x
    return C


def left(A,J,m):
    # Rank one modulo 5, normalized at the first basis vector.
    u={i:int(i==J[0]) for i in J}
    for _ in range(D+2):
        b={j:sum(u[i]*A[i,j] for i in J)%m for j in J}
        v={j:x*pow(b[J[0]],-1,m)%m for j,x in b.items()}
        if u==v:
            return u
        u=v
    raise AssertionError("bad contraction")


def scaled(A,J,s,rows,cols):
    B={}
    for i,a in zip(J,rows):
        for j,b in zip(J,cols):
            n=A[i,j]*p**b
            den=p**(a+s)
            assert n%den==0,(i,j,s,n,den)
            B[i,j]=n//den
    return B


def rank(vectors,J):
    pivots={}
    for v in vectors:
        x={i:v[i]%p for i in J}
        for i in J:
            if x[i]:
                if i in pivots:
                    x={j:(x[j]-x[i]*pivots[i][j])%p for j in J}
                else:
                    pivots[i]={j:x[j]*pow(x[i],-1,p)%p for j in J}
                    break
    return len(pivots)


def step(A,v,J):
    return {i:sum(A[i,j]*v[j] for j in J)%p for i in J}


def cycles(A,v,J):
    out=[]
    for i in range(2*len(J)):
        if i>=len(J):
            out.append(v)
        v=step(A,v,J)
    return out


def seed(v,J,a,b):
    w={}
    for i,h in zip(J,a):
        assert v[i]%(p**(h+b))==0
        w[i]=v[i]//p**(h+b)%p
    return w


def violate(A,J,v,w,B=None):
    dim=rank([cycles(A,{j:int(i==j) for j in J},J)[0] for i in J],J)
    def count(x):
        vec=cycles(A,x,J)
        if B is not None:
            vec+=cycles(A,step(B,x,J),J)
        return rank(vec,J)
    u,t=count(v),count(w)
    assert u+t>dim,(u,t,dim)
    return (u,t,dim)


def check(d):
    C=op(d)
    lam=left(C,I,M)
    v={i:C[i,0] for i in L}
    T={(i,j):(C[i,j]-v[i]*lam[j])%M for i in L for j in L}
    for (i,j),x in T.items(): assert x%p**i==0
    seedone={i:int(i==2) for i in L}
    h=d%20
    g=d%100
    E0=(0,)*len(L)
    E1=(0,1)+(2,)*(len(L)-2)
    E2=(0,0)+(2,)*(len(L)-2)
    E3=(0,)+(1,)*(len(L)-1)
    def test(s,a,b):
        return violate(scaled(T,L,s,a,a),L,seed(v,L,a,b),seedone)
    if d%5==0:
        t=1
        while d%5**(t+1)==0:t+=1
        return test(2,E0,t+2)
    if h in (11,16,18):
        return test(3,E3,2)
    if h not in (3,4,6):
        return test(2,E0,2)
    if h==6 and g!=6:
        return test(2,E0,3)
    if g in (3,4,43,64,83,84):
        return test(3,E1,3)
    if g==23:
        scaled(T,L,4,E2,E1)
        scaled(T,L,3,E1,E2)
        B=scaled(T,L,3,E1,E1)
        H={(i,j):sum(T[i,k]*T[k,j] for k in L) for i in L for j in L}
        return violate(scaled(H,L,7,E1,E1),L,seed(v,L,E1,3),seedone,B)
    if g==44:
        return test(4,E1,3)
    assert g in (6,24,63)
    s,a=(2,E0) if g==6 else (3,E1)
    S=scaled(T,L,s,a,a)
    mu=left(S,L,5**(D-5))
    if g==63:
        mv=sum(mu[i]*v[i]//p**a[t] for t,i in enumerate(L))
        assert (mv%5**5==0)==(d%500==263)
        if d%500!=263:
            return 'mu'
    u={i:T[i,2] for i in L2}
    # Store 5^2 times T' to allow nonintegral entries.
    A={(i,j):p**2*T[i,j]-p**(2-a[t])*T[i,2]*mu[j]
       for i in L2 for t,j in enumerate(L) if j in L2}
    if g==6:
        b=(0,1)+(2,)*(len(L2)-2)
        S=scaled(A,L2,7,b,b)
    elif g==24:
        b=(0,)+(1,)*(len(L2)-1)
        S=scaled(A,L2,6,b,b)
    else:
        b=(0,1,3)+(4,)*(len(L2)-3)
        S=scaled(A,L2,8,b,b)
        for i,r in zip(L2,(None,[0,1,0],[1,1,0])):
            if r: assert [S[i,j]%5 for j in L2[:3]]==r
        assert S[4,8]%5==1
    sv=seed(v,L2,b,4)
    if d==6:
        assert mu[4]%5==1 and (lam[4]-lam[2])%5==0
        return 'six'
    return violate(S,L2,sv,seed(u,L2,b,4 if g==63 else 5))


if __name__=='__main__':
    from collections import Counter
    sample=tuple(i for i in range(6,1007) if i%4!=1)+(3125*2,3125*3)
    results=Counter(check(d) for d in sample)
    print('orders',len(sample),'from 6 through 1006, then 6250 and 9375')
    print('ranks (a,w,stable), mu exclusions, d=6 case',results)
