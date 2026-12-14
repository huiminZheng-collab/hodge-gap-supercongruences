"""Independent checks for full, half and reciprocal sixth-power sums.
Use exact rational weights in small examples, and scaled p-units in larger ones.
No imports from the manuscript verification programs.
"""
from fractions import Fraction as Q
from math import comb, factorial, prod


def require(t, info):
    if not t:
        raise ArithmeticError(info)


def parts(a,p):
    if a==0:
        raise ArithmeticError('zero')
    v=0
    while a%p==0:
        a//=p
        v+=1
    return v,a


def vp(a,p):
    return parts(a,p)[0] if a else 10**6


def mod(a,M):
    return a.numerator*pow(a.denominator,-1,M)%M


def trace(p):
    def term(d,h,j):
        row=[0]*(p+1)
        row[j]=1
        for m,r in [(2,d),(8,h)]:
            for i in range(m,p+1,m):
                for _ in range(r):
                    for k in range(p,i-1,-1):
                        row[k]-=row[k-i]
        return row[p]
    return term(12,0,1)+32*term(4,8,3)


def lagrange(x,k,i):
    return prod((Q(x)-j)/(i-j) for j in range(1,k+1) if i!=j)


def test(p,ns,K=6):
    ap=trace(p)
    end=p*p*max(ns)*K
    B=0
    while p**(B+1)<=2*end:
        B+=1
    S=p**(6*B)
    M=p**38
    L=S*M
    full={j*i*n for n in ns for j in (1,p,p*p) for i in range(1,K+1)}
    half={j*n for n in ns for j in (1,p,p*p)}
    indices=full | {(x+1)//2 for x in half}
    track={x*i for x in ns for i in range(1,K+1)} | {(x-1)//2 for x in ns}
    total,W,v,u=0,0,0,1
    F,I,A={},{},{0:(0,1)}
    for k in range(1,end+1):
        total=(total+pow(p,6*v,L)*pow(u,6,L))%L
        if k in indices:
            F[k]=total
        b,d=parts(2*k-1,p)
        c,e=parts(k,p)
        v+=b-c
        u=u*d*pow(2*e,-1,L)%L
        require(0<=v<=B-c,(p,k,"unit tracking"))
        if k in track:
            A[k]=v,u
        if k<=max(half):
            W=(W+p**(6*(B-c-v))*pow(e*u,-6,L))%L
            if k in half:
                I[k]=W

    def residual(n,short=False):
        h=lambda x:(x+1)//2 if short else x
        v,u=A[(n-1)//2 if short else n]
        c,e=parts(n,p)
        r=(F[h(p*p*n)]-ap*F[h(p*n)]+p**5*F[h(n)])%L
        divisor=p**(6*(v+c))
        require(not r%divisor and divisor<=S, (p,n,"normalization"))
        return (r//divisor)*pow(u*e,-6,M)*(64 if short else 1)%M

    def reciprocal(n):
        v,u=A[n]
        j=(p**(6*v)*pow(u,6,L)*(p**12*I[p*p*n]-ap*p**6*I[p*n]+p**5*I[n]))%L
        require(not j%S,(p,n,"reciprocal scale"))
        return j//S

    def exact(n):
        def alpha(j):
            return Q(comb(2*j,j),4**j)
        def values(l):
            return (sum(alpha(j)**6 for j in range(l)),
                    sum(alpha(j)**6 for j in range((l+1)//2)),
                    sum((j*alpha(j))**-6 for j in range(1,l+1)))
        a,b,c=(values(n*i) for i in (1,p,p*p))
        plus=(c[0]-ap*b[0]+p**5*a[0])/(n*alpha(n))**6
        minus=(c[1]-ap*b[1]+p**5*a[1])/(n*alpha((n-1)//2)/2)**6
        inv=alpha(n)**6*(p**12*c[2]-ap*p**6*b[2]+p**5*a[2])
        return tuple(mod(q,M) for q in (plus,minus,inv))

    e=11-(p==5)
    spec={3:(11,2,2),5:(10,4,0),7:(11,2,1),59:(12,4,-8),97:(12,22,8)}
    for n in ns:
        us=[residual(i*n) for i in range(1,K+1)]
        r=residual(n,True)
        j=reciprocal(n)
        v,u=A[n]
        an=p**(6*v)*pow(u,6,M)%M
        require(min(vp(a,p) for a in us+[r,j])>=e,(p,n,"valuation"))
        if p<=7 and n<=7:
            require((us[0],r,j)==exact(n),(p,n,"rational check"))
        if p in spec:
            ell,intercept,slope=spec[p]
            require((r+p**ell*(intercept-slope*n*pow(2,-1,p)))%p**(ell+1)==0,(p,n,"half digits"))
            if slope:
                require(vp((us[0]+r)%M,p)==ell+vp(3*n,p),(p,n,"exact mixed valuation"))
        for k in range(1,K+1):
            d=e+(int(p>=11 or p==5) if k==1 else 1+int(p>=5))
            w=k+10-(p==5)-(k+2)//(p-1)+vp(factorial(k+2),p)
            t=max(d,w)+k*vp(n,p)
            h=t+vp(prod(range(3,2*k+2,2)),p)
            b=t+vp(factorial(k),p)
            require(max(h,b)<38,(p,n,"precision"))
            half_test=r
            inv_test=j
            for i,a in enumerate(us[:k],1):
                half_test+=mod(lagrange(Q(-1,2),k,i),M)*a
                inv_test-=(an*lagrange(0,k,i)-lagrange(-1,k,i))*a
            require(half_test%p**h==0,(p,n,k,"half interpolation",h))
            require(inv_test%p**b==0,(p,n,k,"reciprocal interpolation",b))

        print("ROW",p,n,ap,vp(us[0],p),vp(r,p),vp(j,p),vp((us[0]+r)%M,p),sep=",")
    return len(ns)


if __name__=="__main__":
    primes=(3,5,7,11,13,17,19,23,29,59,97)
    count=sum(test(p,sorted({1,3,5,7,p,3*p}) if p<=13 else [1,3,5,7]) for p in primes)
    print("EXTENSIONS_OK",len(primes),count,12*count,sep=",")
