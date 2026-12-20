"""Check witnesses using complete blocks and falling-factorial moments.
No imports from descent.py, no optional dependencies. Python >=3.10.
"""
from math import comb, gcd, prod, factorial, isqrt
from pathlib import Path
from collections import Counter

def need(test,reason):
    if not test:raise ValueError(reason)

def inventory(d):
    mlist=[(m,sum(gcd(j,m)==1 for j in range(1,m))) for m in range(2,2*d*d+1)]
    def rec(r,t):
        if not r:
            yield ()
            return
        for m,g in mlist:
            if m>=t and g<=r:
                for s in rec(r-g,m):
                    yield (m,)+s
    return [z for z in rec(d,2) if d%2 or z!=(2,)*d]

def simple(q):
    return q>=2 and not any(q%i==0 for i in range(2,isqrt(q)+1))

def irreducible(q,L):
    # Test the companion action on F_L^h. Every polynomial x^(L^i)-x,
    # 1 <= i <= h/2, must act by a matrix of full rank.
    h=len(q)-1
    def shift(v):
        return [(a-v[-1]*b)%L for a,b in zip([0]+v,q[:-1])]
    def mult(v,u):
        w=[0]*h
        for x in v:
            w=[(y+x*z)%L for y,z in zip(w,u)]
            u=shift(u)
        return w
    one=[1]+[0]*(h-1)
    x=shift(one)
    y=x
    for _ in range(h//2):
        z=y
        y=one
        m=L
        while m:
            if m%2:y=mult(y,z)
            z=mult(z,z);m//=2
        v=[(a-b)%L for a,b in zip(y,x)]
        M=[]
        for i in range(h):
            M.append(v);v=shift(v)
        for i in range(h):
            j=next((j for j in range(i,h) if M[j][i]),None)
            if j is None:return False
            M[i],M[j]=M[j],M[i]
            for k in range(i+1,h):
                M[k]=[(a*M[i][i]-b*M[k][i])%L for a,b in zip(M[k],M[i])]
    return True

def moment(A,b,N):
    # Build w_t(bi) from the unit products of a full block and its prefix.
    d=len(A)
    m=b**N
    reserve=1
    while factorial(N-1)%(reserve*b)==0: reserve*=b
    big=m*reserve
    ap=[x*pow(y,-1,big)%big for x,y in A]
    V=[]
    v=1
    for i in range(N):
        row=[0]*N
        val=v
        for t in range(b):
            k=i*b+t
            w=val
            for j in range(min(N,k+1)):
                row[j]+=w
                w=w*(k-j)%big
            num=[a+k for a in ap]
            if t!=b-1:
                inv=pow(k+1,-d,big)
                val=val*prod(num)*inv%big
                v=v*inv%big
            v=v*prod(x for x in num if x%b)%big
        V.append([x%big for x in row])
    U=[]
    for i in range(N):
        a=factorial(i)
        r=gcd(a,reserve)
        x=pow(a//r,-1,m)
        need(all(v%r==0 for v in V[0]),'difference')
        U.append([v//r*x%m for v in V[0]])
        V=[[(y-x)%big for x,y in zip(r1,r2)] for r1,r2 in zip(V,V[1:])]
    return U

def traces(U,h,m):
    def mm(A,B):
        cols=list(zip(*B))
        return [[sum(x*y for x,y in zip(u,v))%m for v in cols] for u in A]
    def trace2(A,B):
        return sum(x*y for row,col in zip(A,zip(*B)) for x,y in zip(row,col))%m
    bases=[None,U]
    while len(bases)<(h+1)//2+1:
        bases.append(mm(bases[-1],U))
    return [sum(r[i] for i,r in enumerate(U))%m]+[
        trace2(bases[j//2],bases[j-j//2]) for j in range(2,h+1)]

def audit(d,D,b,L,n,q):
    need(simple(b) and b>2 and simple(L) and L!=b,'prime')
    need(all(m%b for m in D),'good reduction')
    A=[(i,m) for m in D for i in range(1,m) if gcd(i,m)==1]
    h=(d-1)//2
    need(len(A)==d and len(q)==h+1 and q[-1]==1,'degree')
    need(irreducible(q,L),'pair polynomial')
    W=b**(d-1)
    p=[0]*(2*h+1)
    for i,x in enumerate(q):
        for j in range(i+1):
            p[h-i+2*j]+=x*comb(i,j)*W**j
    need(p[h]!=0 and p[1]%b,'middle or unit')
    # Newton's identity divides by j. Reserve v_b(h!) extra digits.
    N=n
    c=factorial(h)
    while c%b==0:N+=1;c//=b
    mod=b**N
    raw=traces(moment(A,b,N),h,mod)
    low=0
    if d%2==0:
        exps=sorted((-x*pow(m,-1,b))%b for x,m in A)
        need(all(exps[i]+exps[~i]==b-1 for i in range(d)),'pairs')
        low=(-1)**sum(exps[:d//2])*b**(d//2-1)
    t=[(x-low**i-pow(b,d*i,mod)*pow(1-b**i,-1,mod))%mod for i,x in enumerate(raw,1)]
    need(b**(2*n)>4*comb(2*h,h)**2*W**h,'precision')
    for i in range(1,h+1):
        need(p[i]**2<=comb(2*h,i)**2*W**i,'Weil')
        need((i*p[i]+sum(p[i-j]*x for j,x in enumerate(t[:i],1)))%mod==0,'Newton')
    return h

def main():
    inp=Path(__file__).with_name('witnesses.tsv').read_text(encoding='utf-8-sig')
    count=Counter()
    index=[(d,a) for d in range(5,13) for a in inventory(d)]
    rows=inp.splitlines()
    need(len(index)==len(rows),'number')
    for line,(d,D) in zip(rows,index):
        a,C,b,L,n,q=line.split()
        need(int(a)==d and tuple(map(int,C.split(',')))==D,'inventory')
        count[d]+=audit(d,D,int(b),int(L),int(n),list(map(int,q.split(','))))
    print('total pure traces',sum(count.values()),'certificates',len(index))
    for d in range(5,13):print('d',d,'power sums',count[d])
if __name__=='__main__':main()
