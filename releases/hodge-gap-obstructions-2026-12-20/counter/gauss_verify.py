"""Independent exact verification via BCM Theorem 1.3 and finite-field Gauss sums.
Numpy int64 is used only for vectorized modular arithmetic, with checked bounds.
"""
from collections import defaultdict,Counter
from math import gcd,isqrt
from itertools import product
from ast import literal_eval
import sys
import numpy as np

def factors(n):
    j=2
    while j*j<=n:
        while n%j==0:
            yield j
            n//=j
        j+=1
    if n>1:yield n

def mu(n):
    f=list(factors(n))
    return (-1)**len(f) if len(f)==len(set(f)) else 0

def field(b,e):
    # Find primitive x in F_b[x]/(x^e - sum_i c_i x^i).
    N=b**e-1
    for c in product(range(b),repeat=e):
        if not c[0]:continue
        def mul(x,y):
            a=[0]*(2*e-1)
            for i in range(e):
                for j in range(e):a[i+j]+=x[i]*y[j]
            for i in range(2*e-2,e-1,-1):
                for j in range(e):a[i-e+j]+=a[i]*c[j]
            return tuple(v%b for v in a[:e])
        one=(1,)+(0,)*(e-1)
        def power(n):
            x=(0,1)+(0,)*(e-2) if e>1 else c
            y=one
            while n:
                if n%2:y=mul(x,y)
                x=mul(x,x);n//=2
            return y
        if power(N)!=one or any(power(N//l)==one for l in set(factors(N))):continue
        # An element of order N accounts for all nonzero elements, proving it is a field.
        # Power traces via Newton sums of x^e - sum c_i*x^i.
        T=[e%b]
        for i in range(1,e):
            T.append((i*c[e-i]+sum(c[e-j]*T[i-j] for j in range(1,i)))%b)
        tr=[]
        log0={}
        y=one
        for i in range(N):
            tr.append(sum(a*z for a,z in zip(y,T))%b)
            if not any(y[1:]):log0[y[0]]=i
            y=tuple(((y[j-1] if j else 0)+y[-1]*c[j])%b for j in range(e))
        assert len(log0)==b-1 and y==one
        return tr,log0
    raise RuntimeError("no primitive polynomial")

def primes(b,N):
    M=b*N
    for h in range(max(1,200000//M),100000):
        l=1+h*M
        if any(l%i==0 for i in range(2,isqrt(l)+1)):continue
        for u in range(2,l):
            v=pow(u,h,l)
            if all(pow(v,M//f,l)!=1 for f in set(factors(M))):
                yield l,v
                break

def gauss(tr,b,L,v):
    # v has order b*N.  G_j = sum_i psi(g^i) omega^(ij), omega=v^b.
    N=len(tr)
    assert max(factors(N))*L*L<2**63
    omega=pow(v,b,L)
    W=np.empty(N,dtype=np.int64); z=1
    for i in range(N):
        W[i]=z; z=z*omega%L
    psi=np.array([pow(v,N*a,L) for a in range(b)],dtype=np.int64)
    x=psi[tr]
    def fft(data):
        B,n=data.shape
        if n==1:return data
        m=next(factors(n)); u=n//m
        y=fft(data.reshape(B,u,m).transpose(0,2,1).reshape(B*m,u)).reshape(B,m,u)
        J=np.arange(m)
        y=y*W[(N//n)*np.outer(J,np.arange(u))%N]%L
        A=W[(N//m)*np.outer(J,J)%N]
        return (A@y%L).reshape(B,n)
    G=fft(x.reshape(1,N))[0]
    assert G[0]==L-1
    neg=np.arange(N)
    assert np.all(G[1:]*G[-1:0:-1]%L==np.where(neg[1:]%2,L-(N+1)%L,(N+1)%L))
    return G,W

def residue(d,A,t,b,e,L,G,W,log0):
    q=b**e; N=q-1
    powers=Counter({1:-d})
    for m in A:
        for j in range(1,m+1):
            if m%j==0:powers[j]+=mu(m//j)
    P=[j for j,k in powers.items() for _ in range(k)]
    D=[j for j,k in powers.items() for _ in range(-k)]
    assert sum(P)==sum(D) and sum(bool(j%b==0) for j in P+D)==0
    M=1
    for j,k in powers.items():M=M*pow(j,j*k,b)%b
    sgn=(-1)**sum(D)
    c=log0[(sgn*t*pow(M,-1,b))%b]
    I=np.arange(N)
    z=W[c*I%N]
    sp=np.zeros(N,dtype=np.int64); sd=sp.copy()
    for j in P:
        ex=j*I%N
        z=z*G[ex]%L;sp+=(ex==0)
    for j in D:
        ex=(-j)*I%N
        z=z*G[ex]%L;sd+=(ex==0)
    s=np.minimum(sp,sd)
    xp=np.array([pow(q,j-int(s[0]),L) for j in range(int(max(s))+1)],dtype=np.int64)
    z=z*xp[s]%L
    return int(z.sum())*pow(1-q,-1,L)*(-1)**(len(P)+len(D))%L

def check():
    if not __debug__:raise RuntimeError("run without -O")
    todo=defaultdict(list)
    for f in sys.argv[1:]:
        for line in open(f,encoding="utf-8-sig"):
            d,A,t,entry=literal_eval(line)
            if entry is None:continue
            b,l,T,_,_,_=entry
            for e,x in enumerate(T,1):
                todo[b,e].append((d,A,t,x))
    for m,x in zip([3,4,6],[13,-7,13]):todo[23,1].append((3,(2,m),-1,x))
    count=0
    for (b,e),recs in sorted(todo.items()):
        q=b**e; N=q-1
        tr,log0=field(b,e)
        modulus=1
        aux=[]
        for L,v in primes(b,N):
            G,W=gauss(tr,b,L,v)
            for d,A,t,x in recs:
                z=residue(d,A,t,b,e,L,G,W,log0)
                assert z==x%L,(d,A,t,b,e,L,z,x%L,x)
            modulus*=L;aux.append(L)
            if modulus**2>max(4*d*d*q**(d-1) for d,A,_,_ in recs):break
        assert all(x*x<=d*d*q**(d-1) for d,_,_,x in recs)
        count+=len(recs)
        print("b",b,"e",e,"checks",len(recs),"auxiliary moduli",aux,flush=True)
    print("verified traces",count)

if __name__=="__main__":check()
