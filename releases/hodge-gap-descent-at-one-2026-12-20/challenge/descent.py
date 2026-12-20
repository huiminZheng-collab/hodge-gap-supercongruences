"""Base extension certificates for the rational tau=1 pure part.
Python >=3.10. No external libraries or imports from other packages.
Arguments: search dmin dmax; verify witnesses.tsv; half half.tsv
"""
import sys
from math import gcd, comb, prod
from functools import lru_cache

def require(ok,*why):
    if not ok: raise ArithmeticError(why)

def candidates(d):
    size=2*d*d+1
    phi=list(range(size))
    for m in range(2,size):
        if phi[m]==m:
            for t in range(m,size,m):phi[t]-=phi[t]//m
    choices=[[] for _ in range(d+1)]
    choices[0].append(())
    for m in range(2,size):
        for i in range(phi[m],d+1):
            choices[i].extend(a+(m,) for a in choices[i-phi[m]])
    yield from sorted(choices[d])

@lru_cache(None)
def primitive(m):
    return tuple((i,m) for i in range(1,m) if gcd(i,m)==1)

def alphas(D):
    return sum((primitive(m) for m in D),())

def ordinary(alpha,b):
    c=s=1
    d=len(alpha)
    for k in range(b-1):
        c=c*prod(x+k*m for x,m in alpha)*pow((k+1)**d*prod(m for x,m in alpha),-1,b)%b
        if not c:break
        s+=c
    return s%b

@lru_cache(None)
def lagrange(b,n):
    # At y>=n, L_j(y)=(-1)^(n-1-j) binom(y,j) binom(y-j-1,n-j-1).
    return [[int(i==y) for i in range(n)] if y<n else
            [(-1)**(n-1-j)*comb(y,j)*comb(y-j-1,n-j-1) for j in range(n)] for y in range(n*b)]

@lru_cache(None)
def vp(x,b):
    require(x>0)
    v=0
    while x%b==0:x//=b;v+=1
    return v,x

def transfer(alpha,b,n):
    """Interpolation in an integral-valued node basis, precision b^n."""
    mod=b**n
    v=0
    unit=1
    av=[0]
    au=[1]
    d=len(alpha)
    den=prod(m for x,m in alpha)
    for k in range(b*n-1):
        c,u=vp(k+1,b)
        v-=d*c
        num=1
        for x,m in alpha:
            a,t=vp(x+m*k,b)
            v+=a
            num*=t
        unit=unit*num*pow(u**d*den,-1,mod)%mod
        av.append(v)
        au.append(unit)
    L=lagrange(b,n)
    U=[]
    for i in range(n):
        r=[0]*n
        iv=pow(au[i],-1,mod)
        for k in range(i*b,(i+1)*b):
            h=av[k]-av[i]
            require(h>=0,b,i,k)
            if h>=n:continue
            weight=b**h*au[k]*iv%mod
            r=[x+weight*y for x,y in zip(r,L[k])]
        U.append([x%mod for x in r])
    return U

def leading(U,h,mod):
    """First h coefficients via a one-coordinate Schur complement."""
    n=len(U)
    det=[1]
    for i in range(n-1,-1,-1):
        r=[1,-U[i][i]]
        l=min(n-i,h)
        if l>=2:
            b=U[i][i+1:]
            v=[q[i] for q in U[i+1:]]
            D=[q[i+1:] for q in U[i+1:]]
            for j in range(2,l+1):
                r.append(-sum(x*y for x,y in zip(b,v))%mod)
                if j<l:v=[sum(x*y for x,y in zip(row,v))%mod for row in D]
        det=[sum(x*r[k-j] for j,x in enumerate(det[:k+1]))%mod for k in range(l+1)]
    return det

def polynomial(alpha,b):
    d=len(alpha)
    h=(d-1)//2
    w=d-1
    W=b**w
    n=1
    while b**(2*n)<=4*comb(2*h,h)**2*W**h:n+=1
    mod=b**n
    a=leading(transfer(alpha,b,n),h,mod)
    remove=[b**j for j in range(d,n)]
    if d%2==0:
        sign=prod((-1)**((-x*pow(m,-1,b))%b) for x,m in alpha if 2*x<m)
        halves=alpha.count((1,2))
        require(halves%2==0,'halves')
        sign*=(-1)**((halves//2)*((b-1)//2))
        remove.append(sign*b**(d//2-1))
    for root in remove:
        for i in range(1,h+1):a[i]=(a[i]+root*a[i-1])%mod
    a=[x-mod if 2*x>mod else x for x in a]
    require(all(x*x<=comb(2*h,i)**2*W**i for i,x in enumerate(a)),'bound',alpha,b)
    if not a[h]:return None
    q=[]
    for j in range(h+1):
        q.append(a[j]-sum(q[i]*comb(h-i,(j-i)//2)*W**((j-i)//2) for i in range(j-2,-1,-2)))
    return a,q[::-1],n

def trim(g):
    while g and not g[-1]:g.pop()
    return g

def reduce_poly(g,f,p):
    while len(g)>=len(f):
        t=g.pop()*pow(f[-1],-1,p)%p
        i=len(g)-len(f)+1
        for j,x in enumerate(f[:-1]):g[i+j]=(g[i+j]-x*t)%p
    return trim(g)

def power(t,m,f,p):
    def mul(g,h):
        a=[0]*(len(g)+len(h)-1)
        for i,x in enumerate(g):
            for j,y in enumerate(h):a[i+j]=(a[i+j]+x*y)%p
        return reduce_poly(a,f,p)
    y=[1]
    while m:
        if m%2:y=mul(y,t)
        m//=2
        if m:t=mul(t,t)
    return y

def irreducible(q,p):
    f=[x%p for x in q]
    t=[0,1]
    for i in range((len(q)-1)//2):
        t=power(t,p,f,p)
        y=t[:]+[0]*max(0,2-len(t))
        y[1]=(y[1]-1)%p
        x=f[:]
        y=trim(y)
        while y:x,y=y,reduce_poly(x,y,p)
        if len(x)>1:return False
    return True

def prime(n):
    return n>1 and all(n%k for k in range(2,int(n**.5)+1))

def search(lo,hi):
    for d in range(lo,hi+1):
        for D in candidates(d):
            if D==(2,)*d and d%2==0:continue
            alpha=alphas(D)
            for b in range(3,120,2):
                if not prime(b) or any(m%b==0 for m in D) or not ordinary(alpha,b):continue
                rec=polynomial(alpha,b)
                if not rec:continue
                a,Q,n=rec
                l=next((p for p in range(3,260,2) if p!=b and prime(p) and irreducible(Q,p)),0)
                if l:
                    print(d,','.join(map(str,D)),b,l,n,','.join(map(str,Q)),sep='\t',flush=True)
                    break
            else:print('FAIL',d,D,file=sys.stderr,flush=True)

def verify(path):
    counts={}
    for row in open(path,encoding='utf-8-sig'):
        d,K,b,l,n,R=row.strip().split('\t')
        d,b,l,n=map(int,(d,b,l,n))
        D=tuple(map(int,K.split(',')))
        Q=list(map(int,R.split(',')))
        require(prime(b) and prime(l) and b!=l and b>2 and all(m%b for m in D))
        alpha=alphas(D)
        require(len(alpha)==d and ordinary(alpha,b),d,D,b)
        a,F,n0=polynomial(alpha,b)
        require(n==n0 and Q==F and irreducible(F,l) and a[1]%b,d,D,b)
        counts.setdefault(d,[]).append(D)
    for d,rr in counts.items():
        require(rr==[D for D in candidates(d) if D!=(2,)*d or d%2],d)
        print('d',d,'verified',len(rr),'including all half' if d%2 else 'excluding all half')
    require(sorted(counts)==list(range(5,13)),'missing rank')
    print('total',sum(map(len,counts.values())))

def expand(q,W):
    h=len(q)-1
    a=[0]*(2*h+1)
    for i,x in enumerate(q):
        for j in range(i+1):
            a[h-i+2*j]+=x*comb(i,j)*W**j
    return a

def half(path):
    items=[]
    for row in open(path,encoding='ascii'):
        d,b,l,n,P,R=row.strip().split('\t')
        d,b,l,n=map(int,(d,b,l,n))
        P=list(map(int,P.split(',')))
        R=list(map(int,R.split(',')))
        require(prime(b) and prime(l) and b!=l and b>2 and d>=6 and d%2==0)
        require(P[-1]==R[-1]==1 and len(P)-1==d//4,d,'degree')
        a,Q,n0=polynomial(alphas((2,)*d),b)
        Q0=[0]*(len(P)+len(R)-1)
        for i,x in enumerate(P):
            for j,y in enumerate(R):Q0[i+j]+=x*y
        require(n0==n and Q==Q0 and irreducible(P,l) and irreducible(R,l),d,'factor')
        ap,am=[expand(q,b**(d-1)) for q in (P,R)]
        require(ap[1]%b and all(x%b==0 for x in am[1:]),d,'unit slope')
        require(am[1]%b**2 and all(x%b**(i+1)==0 for i,x in enumerate(am) if i>=2),d,'slope one')
        print('d',d,'b',b,'ell',l,'ranks',len(ap)-1,len(am)-1,'simple slopes 0,1')
        items.append(d)
    require(items==list(range(6,25,2)),'missing half data')

if __name__=='__main__':
    if sys.argv[1]=='search':search(int(sys.argv[2]),int(sys.argv[3]))
    elif sys.argv[1]=='verify':verify(sys.argv[2])
    elif sys.argv[1]=='half':half(sys.argv[2])
    else:raise ValueError('Use search dmin dmax, verify witnesses.tsv or half half.tsv')
