"""Checks for the sheared output lattice. Python >=3.10."""
from fractions import Fraction as F
from math import factorial, gcd, comb
from functools import lru_cache
from collections import Counter

def check(condition,obj):
    if not condition: raise ArithmeticError(obj)

def choose(x,j):
    ans=F(1)
    for i in range(j): ans*=F(x-i,i+1)
    return ans

def vp(x,p):
    if not x: return 10**6
    e=0
    while x%p==0: x//=p;e+=1
    return e

def mod(x,m):
    x=F(x)
    return x.numerator*pow(x.denominator,-1,m)%m

def sample_parameters(p,d):
    # All entries in primitive orbits with p prime to the denominators.
    out=[]
    m=2 if p!=3 else 7
    while len(out)<d:
        cir=[F(j,m) for j in range(1,m) if gcd(j,m)==1]
        if m%p and len(cir)<=d-len(out): out+=cir
        m=m+1 if m<13 else 2
    return out

def series_at_infinity(alpha,L):
    delta=F(len(alpha),2)
    q=[F(1)]+[F(0)]*L
    for a in alpha:
        for i in range(L,0,-1):q[i]+=q[i-1]*a
    h=[F(1)]
    # (1+t)^delta P(t/(1+t))=Q*(t)P(t), Q* = product(1+a t)
    for j in range(1,L):
        h.append(sum((choose(delta-i,j+1-i)-q[j+1-i])*h[i] for i in range(j))/j)
    return h

def digits(a,p,m,N):
    # Exact unit products of complete length-p blocks and the last prefix.
    d=len(a);a=Counter(a);z=1;out=[]
    for n in range(N):
        z0=z;row=[z0];pre=1
        for b in range(p):
            u=1; units=1
            for t,k in a.items():
                v=mod(t+p*n+b,m)
                powv=pow(v,k,m)
                u=u*powv%m
                if v%p: units=units*powv%m
            den=1 if b==p-1 else pow(1+p*n+b,-d,m)
            z=z*units*den%m
            if b!=p-1:
                pre=pre*u*den%m
                row.append(z0*pre%m)
        out.append(row)
    return out

def interpolate(values,p,n):
    # We reserve vp((n-1)!) digits beyond the working n before Newton interpolation.
    m=p**n
    M=m*p**vp(factorial(n-1),p)
    c=[0]*n;basis=[1]
    for j in range(n):
        fact=factorial(j)
        u=p**vp(fact,p)
        check(values[0]%u==0,('difference',j))
        scalar=(values[0]//u)*pow(fact//u,-1,m)%m
        for k,t in enumerate(basis): c[k]=(c[k]+scalar*t)%m
        basis=[((basis[i-1] if i else 0)-j*t)%m for i,t in enumerate(basis)]+[1]
        values=[(b-a)%M for a,b in zip(values,values[1:])]
    for i in range(n):
        check(c[i]%(p**i)==0,('row',i))
    return c

def polynomial(alpha):
    q=[F(1)]
    for a in alpha:
        q=[a*q[0]]+[q[i-1]+a*q[i] for i in range(1,len(q))]+[q[-1]]
    return q

def column(alpha,j):
    # Coefficient of y^j in the polynomial kernel, by ordinary division.
    d=len(alpha);q=polynomial(alpha)
    h=[F(0)]*(d+1)
    for b in range(j+1):
        h=[-x for x in h]
        h[0]+=q[b]
        if b==0:
            h=[x-(-1)**d*y for x,y in zip(h,q)]
        for i in range(d,0,-1):
            h[i-1]-=h[i]
        check(h[0]==0,('column',d,j))
        h=h[1:]+[F(0)]
    y=[-x for x in h]
    y[d-1-j]-=(-1)**(d+j)
    while y and not y[-1]: y.pop()
    return y

def horner(c,x,m):
    y=0
    for a in reversed(c): y=(y*x+a)%m
    return y


def blocks(alpha,p):
    d=len(alpha);g=(d-1)//2; e=d//2; delta=F(d,2)
    w=d-1; D=d-2;eta=(-1)**w;step=p-1
    target=w+2
    modulus=p**target
    qmax=1
    while step*qmax-len_base(qmax,p)<target:qmax+=1
    # Formula (10). All coefficients except the explicit p-powers are integral.
    P=[mod(t,modulus) for t in series_at_infinity(alpha,step*qmax+1)]
    V=[1]
    for i in range(1,len(P)):
        V.append(-sum(P[j]*V[i-j] for j in range(1,i+1))%modulus)
    @lru_cache(None)
    def scalar(a,q):
        L=(g-1-a)//step
        check(0<=L<q,(a,q,'cut'))
        s=sum((-1)**u*comb(q,u)*choose(a-delta+p*u,q-1) for u in range(L+1))
        return mod(F((-1)**q*p**(step*q),q)*s,modulus)
    R={}
    for i in range(e,D+1):
        for k in range(g):
            total=0
            q0=(i-k+step-1)//step
            for q in range(q0,qmax):
                j=step*q-i+k
                total+=sum(V[j-b]*P[b]*scalar(k-b,q) for b in range(j+1))
            z=((-1)**i*total)%modulus
            check(vp(z,p)>=max(i-g+1,g-k+(d%2==0),step*q0-len_base(q0,p)),
                ('bound',i,k))
            R[i,k]=z
    sym={}
    for (i,k),x in R.items():
        y=eta*R[D-k,D-i]
        check((x+y)%p**(i+1-k)==0,('sym',p,d,i,k,x,y))
        sym[i,k]=(x-y)*pow(2,-1,modulus)%modulus
    return R,sym

def len_base(a,p):
    j=0
    while a>=p:a//=p;j+=1
    return j

def basis(alpha):
    d=len(alpha);g=(d-1)//2; e=d//2;D=d-2
    b={k:[0]*k+[1] for k in range(g)}
    for i in range(e,D+1):
        f=column(alpha,D-i)
        b[i]=[F(t,2) if j<g else t for j,t in enumerate(f)]
    return b

def matrix(alpha,p):
    d=len(alpha);g=(d-1)//2; e=d//2;w=d-1;D=d-2
    target=w+2
    n=3*d+6
    loss=lambda count:sum(vp(2*i+2-d,p) for i in range(e,count))
    while n-loss(n)<target:n+=1
    check(n-len_base(d+2*n,p)-loss(w)>=target,'tail precision')
    m=p**n; M=m*p**vp(factorial(n-1),p)
    weights=digits(alpha,p,M,n)
    b=basis(alpha)
    # Exact coefficient arrays of the high basis and D(z^j), modulo the
    # working precision. No use of the Laurent primitive or disk trace.
    tab={i:[mod(x,m) for x in b[i]] for i in b if i>=e}
    row=[mod(x,m) for x in polynomial(alpha)]
    for i in range(w,n):
        t=[-x%m for x in row[:-1]]
        tab[i]=t
        row=[(u+v)%m for u,v in zip([0]+row,row+[0])]
    check(all(len(tab[i])==i+1 for i in tab),'degree')
    out={}
    for k,f in b.items():
        cf=[mod(t,M) for t in f]
        vals=[sum(a*horner(cf,p*i+v,M) for v,a in enumerate(r))%M
                for i,r in enumerate(weights)]
        h=interpolate(vals,p,n)
        cur=m
        for i in range(n-1,e-1,-1):
            row=tab[i]
            px=p**vp(2*i+2-d,p)
            check(h[i]%px==0,('integrality',p,d,i,k))
            cur//=px
            t=h[i]//px*pow(row[i]//px,-1,cur)%cur
            for j in range(i):h[j]=(h[j]-t*row[j])%cur
            if i<=D:out[i,k]=t
        if e>g:check(h[g]%cur==0,('central',p,d,k))
        for i in range(g):out[i,k]=h[i]%cur
    return out

def test(alpha,p):
    d=len(alpha);g=(d-1)//2; e=d//2;w=d-1;D=d-2
    I=list(range(g))+list(range(e,D+1))
    eta=(-1)**w
    B=matrix(alpha,p)
    R,T=blocks(alpha,p)
    M={}
    defects=0
    for i in I:
        for j in I:
            factor=p**(i+(i>=e))
            defects+=B[i,j]%factor!=0
            def adjusted(A):
                return B[i,j]-sum(A[i,k]*B[k,j] for k in range(g)) if i>=e else B[i,j]
            check(adjusted(R)%factor==0,('shear',p,d,i,j))
            v=adjusted(T)
            check(v%factor==0,('symplectic shear',p,d,i,j))
            M[i,j]=(v//factor)%p**2
    for i in I:
        for j in I:
            x=sum(M[i,k]*(eta if k<g else 1)*M[j,D-k] for k in I)
            y=(eta if i<g else 1) if j==D-i else 0
            check((x-y)%p**2==0,('pairing',p,d,i,j))
    return len(I)**2,defects,sum(vp(a,p)<i-k for (i,k),a in R.items())

if __name__=='__main__':
    total=[0,0,0]
    print('p d type entries uncorrected_failures vR_less_than_distance')
    cases=[(3,d) for d in [3,4,5,7,8,9,10,11,16,20,26,32,44,56]]
    cases+=[(5,d) for d in [6,17,22,25,30,42]]
    cases+=[(7,12),(7,45),(11,26)]
    for p,d in cases:
        alpha=sample_parameters(p,d)
        if p==3 and d==8:alpha=[F(1,2)]*d
        c=test(alpha,p)
        print(p,d,'half' if set(alpha)=={F(1,2)} else 'orbit',*c,flush=True)
        total=[x+y for x,y in zip(total,c)]
    print('total',*total)
