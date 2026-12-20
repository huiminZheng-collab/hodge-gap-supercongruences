"""Independent interpolation checks of the disk trace lemma. Python >=3.10."""
from fractions import Fraction as F
from math import factorial, gcd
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

def interpolate(values,p,n,prec):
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
    for i in range(n-prec+1):
        check(c[i]%(p**i)==0,('row',i))
    return [(c[i]//p**i)%(p**prec) for i in range(n-prec+1)]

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

def test(p,alpha):
    d=len(alpha);g=(d-1)//2;delta=F(d,2)
    max_i=d+4*p
    prec=6
    n=max_i+2*prec
    M=p**(n+vp(factorial(n-1),p));m=p**prec
    # Count the total degree in the denominator, not just the distinct values.
    weights=digits(alpha,p,M,n)
    P=[mod(t,m)*p**j%m for j,t in enumerate(series_at_infinity(alpha,prec))]
    cases=[([1],True),([0,1],False),([0]*(d-2)+[1],False)]
    cases.extend((column(alpha,j),True) for j in sorted({0,g//2,g-1}))
    counts=[0]*5
    for f,natural in cases:
        coeffs=[mod(u,M) for u in f]
        vals=[sum(u*horner(coeffs,i*p+b,M) for b,u in enumerate(row))%M
              for i,row in enumerate(weights)]
        H=interpolate(vals,p,n,prec)
        J={i:sum(u*H[i+j] for j,u in enumerate(P) if i+j>=0)%m
             for i in range(1-prec,max_i+1)}
        D=int(((delta-1)*(p-1)+len(f)-1)//p)
        for i in range(max_i+1):
            a=i+1-delta
            if i<=D and (not natural or a<=0):continue
            lhs=0
            for k in range((i+prec-1)//(p-1)+1):
                lhs+=mod(choose(a+k-1,k),m)*J[i-k*(p-1)]
            level=min(prec,1+vp(a.numerator,p))
            check(lhs%p**level==0,('trace',p,d,i,len(f)-1,a,lhs%m))
            counts[0]+=1; counts[1]+=i<=D; counts[2]+=level>=2
            counts[3]+=level>=3;counts[4]+=bool(J[i]%p**(level-1))
    return counts

if __name__=='__main__':
    total=[0]*5
    print('p d trace extension depth>=2 depth>=3 monomial_defects')
    for p,d in [(3,8),(3,9),(3,17),(3,18),(3,27),(3,54),(3,81),
                (5,10),(5,23),(5,25),(5,50),(7,13),(7,47),(7,49),(11,22),(13,27)]:
        alpha=[F(1,2)]*d if (p,d)==(3,8) else sample_parameters(p,d)
        c=test(p,alpha)
        print(p,d,*c)
        total=[u+v for u,v in zip(c,total)]
    print('total',*total)
