"""Real digit matrix, all tail rows through requested precision, label elimination."""
from math import gcd, factorial
from functools import cache
from itertools import product
from collections import Counter
if not __debug__:raise RuntimeError("enable assertions")

P=5
A=20
CORE=(6,6,6,8,9,12,12,13,16,17,18,18,19,24)
X0=(58064214413230,91215232285488,16586605142368)
WORDS=('10101011010101010100','10101011010101010101')
N=34
M=P**N
PREC=P**(N+A)
STEP=4*P**16
def val(x):
    if not x:return 999
    t=0
    while x%P==0:t+=1;x//=P
    return t
def unit(x):return x//P**val(x)
@cache
def nums(m):return [u for u in range(1,m) if gcd(u,m)==1]
@cache
def orbit(m):
    # From A_m(p n)/A_m(n), originally evaluated by stripping powers of p.
    L=N+A
    while L-val(factorial(L-1))<N+A:L+=1
    mod=P**L
    u=nums(m)
    V=[(1,0)]
    for i in range(P*(L-1)):
        v,t=V[-1]
        b=(i+1)*m
        v=v*pow(unit(b),-len(u),mod)%mod
        t-=len(u)*val(b)
        for j in u:
            c=i*m+j
            v=v*unit(c)%mod
            t+=val(c)
        V.append((v,t))
    f=[]
    for i in range(L):
        v,t=V[P*i];w,r=V[i]
        assert t==r
        f.append(v*pow(w,-1,mod)%mod)
    z=[0]*N;fall=[1]
    for i in range(L):
        d=factorial(i);e=P**val(d)
        assert f[0]%e==0
        s=(f[0]//e)*pow(d//e,-1,PREC)%PREC
        for k,v in enumerate(fall[:N]):z[k]=(z[k]+v*s)%PREC
        fall=[a-i*b for a,b in zip([0]+fall,fall+[0])]
        f=[(b-a)%mod for a,b in zip(f,f[1:])]
    assert z[0]==1 and all(val(t)>=i for i,t in enumerate(z))
    # First positive shift via multiplying (pT+j/m)/(pT+1) for each j.
    z1=z[:]
    for j in u:
        b=j*pow(m,-1,PREC)%PREC
        for i in range(N-1,-1,-1):z1[i]=(z1[i]*b+(P*z1[i-1] if i else 0))%PREC
        for i in range(1,N):z1[i]=(z1[i]-P*z1[i-1])%PREC
    return tuple(z),tuple(z1)
def mul(u,v):
    return tuple(sum(u[j]*v[i-j] for j in range(i+1))%PREC for i in range(N))
@cache
def power(m,b,k):
    if k==0:return (1,)+(0,)*(N-1)
    if k==1:return orbit(m)[b]
    return mul(power(m,b,k//2),power(m,b,k-k//2))
def raw(x):
    # Both O3 and O4 have a parameter of residue 4. Every b>=2 is negligible.
    assert min(x)>N+A
    D=[[0]*N for i in range(N)]
    for b in range(2):
        w=power(2,b,x[0])
        for m in CORE:w=mul(w,orbit(m)[b])
        for m,k in zip((3,4),x[1:]):w=mul(w,power(m,b,k))
        if b:assert min(map(val,w))==A
        for j in range(N):
            q=P**min(j,A)
            for i in range(N):
                assert w[i]%q==0
                D[i][j]=(D[i][j]+w[i]//q)%M
            w=[(b*y+P*t)%PREC for t,y in zip([0]+list(w),w)]
    assert all(D[i][j]%P==int(i==j) for i in range(A) for j in range(A))
    return D

def mm(x,y):
    yt=list(zip(*y))
    return [[sum(i*j for i,j in zip(u,v))%M for v in yt] for u in x]
def inv(X):
    n=len(X)
    Y=[r+[int(i==j) for j in range(n)] for i,r in enumerate(X)]
    for i in range(n):
        s=pow(Y[i][i],-1,M)
        Y[i]=[s*t%M for t in Y[i]]
        for j in range(n):
            if j!=i and Y[j][i]:
                s=Y[j][i]
                Y[j]=[(t-s*y)%M for t,y in zip(Y[j],Y[i])]
    return [r[n:] for r in Y]
def add(X,Y,s=1):
    return [[(t+s*u)%M for t,u in zip(x,y)] for x,y in zip(X,Y)]
def scaled(J):
    return [[(P**(A-i)*x)%M for x in r] for i,r in enumerate(J)]
def compress(D):
    L,B=[r[:A] for r in D[:A]],[r[A:] for r in D[:A]]
    C,E=[r[:A] for r in D[A:]],[r[A:] for r in D[A:]]
    Z=inv(L)
    J=mm(Z,B)
    for k in range(N+1):
        H=scaled(J)
        t=mm(Z,add(B,mm(H,add(E,mm(C,J),-1))))
        if t==J:break
        J=t
    else:raise ArithmeticError("compression")
    R=add(L,mm(H,C))
    assert mm(R,J)==add(B,mm(H,E))
    return R
def deflate(C):
    def original(T):
        return [[(P**j*x)%M for j,x in enumerate(r)] for r in T]
    S=original(C)
    V=[[int(i==j) for j in range(A)] for i in range(A)]
    for i in range(A-1):
        inds=range(i+1,A)
        w=[0]*A
        for k in range(N+1):
            v=[(P**(j-i)*w[j])%M for j in inds]
            row=[(C[i][j]+sum(t*C[l][j] for t,l in zip(v,inds)))%M for j in range(A)]
            d=pow(row[i],-1,M)
            nw=[0]*(i+1)+[e*d%M for e in row[i+1:]]
            if nw==w:break
            w=nw
        else:raise ArithmeticError("deflation")
        C[i]=row[:i+1]+[0]*(A-i-1)
        for l in inds:
            for j in inds:C[l][j]=(C[l][j]-C[l][i]*w[j])%M
        V[i][i+1:]=v
    R=original(C)
    assert mm(V,S)==mm(R,V)
    return R
def evaluate(x):return deflate(compress(raw(x)))
def solve(rows,n):
    # Z/5^n elimination with origin tags, low-valuation pivot, two-sided labels.
    m=P**n
    work=[([x%m for x in z],{edge}) for z,edge in rows]
    for _ in range(3):
        if not work:break
        v,i,j=min((val(x),i,j) for i,(z,_) in enumerate(work) for j,x in enumerate(z[:3]))
        if v>=n:break
        row,o=work.pop(i);q=P**v
        if row[3]%q:return o
        u=pow(row[j]//q,-1,m)
        row=[u*s%m for s in row]
        for l,(r,O) in enumerate(work):
            if not r[j]:continue
            assert r[j]%q==0
            work[l]=([(a-r[j]//q*b)%m for a,b in zip(r,row)],O|o)
    for r,o in work:
        assert not any(r[:3])
        if r[3]:return o
    return None
def subset(rows,n):
    seen=solve(rows,n)
    if not seen:return []
    out=[x for x in rows if x[1] in seen]
    assert solve(out,n)
    for t in list(out):
        z=[u for u in out if u!=t]
        if solve(z,n):out=z
    return out
def test(X):
    b=pow(3,sum(X)+39,5)
    R=evaluate(X)
    blocks=list(range(A))
    for i in range(A):
        for j in range(i):
            if R[i][j]%5**21:
                blocks=[blocks[j] if v==blocks[i] else v for v in blocks]
    assert blocks[0]!=blocks[1]
    assert len(set(blocks))==3
    assert all(all(R[i][j]%5**21==0 for i in range(A) for j in range(i)
                       if word[i]!=word[j]) for word in WORDS)
    print('beta',b,'21-digit center words',WORDS,flush=True)
    cols=[add(evaluate(tuple(x+STEP*(k==l) for l,x in enumerate(X))),R,-1) for k in range(3)]
    check=evaluate(tuple(x+STEP*t for x,t in zip(X,(9,11,6))))
    for C,t in zip(cols,(9,11,6)):check=add(check,C,-t)
    assert R==check
    grad=[606,513,1818]
    c={3:3,4:1,2:2,1:2}[b]
    assert R[1][0]%5**22==c*5**21 and R[2][1]%5**22==b*5**21
    assert all(C[1][0]%5**22==g*5**17 and (C[2][1]-5*C[1][0])%5**22==0
               for g,C in zip(grad,cols))
    for word in WORDS:
        rows=[([C[i][j] for C in cols]+[R[i][j]],(j,i))
              for i in range(A) for j in range(i) if word[i]!=word[j]]
        assert not solve(rows,21)
        n=22
        proof=subset(rows,n)
        assert [e for z,e in proof]==[(0,1),(1,2)]
        print('beta',b,'word',word,'first fail',n,'edges',[(e,tuple(s%P**n//P**17 for s in z)) for z,e in proof],flush=True)
def main():
    Q=[1]
    for m in CORE:
        for i in nums(m):
            if i%P==0:
                t=i//P*pow(m,-1,25)%25
                Q=[(x+t*y)%25 for x,y in zip([0]+Q,Q+[0])]
    print('Q mod25',Q)
    assert Q==[14,20,5,0,20,20,5,0,5,20,5,0,0,20,5,0,10,20,5,0,1]
    for r in range(4):
        X=(X0[0]+P**20*r,)+X0[1:]
        print('X',X,flush=True)
        test(X)
    print('PASS')
if __name__=='__main__':main()
