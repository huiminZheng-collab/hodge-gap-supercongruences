"""Exact point counts over F_p and F_(p^2), including the inversion twist.
The quadratic extension of the current base field is used for its norm-one torus.
"""
from math import isqrt

TEST=(5,7,11,17,23,31)
EXTRA=(3,13,19,73,137,257,337)
SQUARES={
    3:(181,-143),5:(181,881),7:(3301,-6303),11:(16405,-42159),
    17:(238021,51905),23:(1144741,25377),31:(4617605,923521)
}


def check(ok,why):
    if not ok:
        raise ArithmeticError(why)


def power(a,n,one,mul):
    r=one
    while n:
        if n%2:
            r=mul(r,a)
        n//=2
        a=mul(a,a)
    return r


def factors(n):
    return [d for d in range(2,n+1) if n%d==0 and all(d%i for i in range(2,isqrt(d)+1))]


def weights(p,r):
    check(r in (1,2) and p>=3 and factors(p)==[p],(p,r))
    q=p**r
    # A base element a+p*b represents a+b*sqrt(d0).
    d0=next(d for d in range(2,p) if pow(d,(p-1)//2,p)==p-1)

    def mul(x,y):
        if r==1:
            return x*y%p
        a,b=x%p,x//p
        c,d=y%p,y//p
        return (a*c+d0*b*d)%p+p*((a*d+b*c)%p)

    def add(x,y):
        return (x%p+y%p)%p+p*((x//p+y//p)%p)

    def neg(x):
        return (-x%p)+p*((-(x//p))%p)

    def gpow(x,n):
        return power(x,n,1,mul)

    divisors=factors(q-1)
    g=next(x for x in range(2,q) if all(gpow(x,(q-1)//d)!=1 for d in divisors))
    powers=[gpow(g,j) for j in range(q-1)]
    check(len(set(powers))==q-1 and 0 not in powers,"generator")
    phi=[0]*q
    for i,x in enumerate(powers):
        phi[x]=(-1)**i
    h=[phi[add(1,neg(x))] for x in powers]

    # Extend by sqrt(g). Choose a with xi=a^(q-1) of order q+1.
    one=(1,0)
    def times(x,y):
        u,v=x
        w,t=y
        return add(mul(u,w),mul(g,mul(v,t))),add(mul(u,t),mul(v,w))

    def extpow(x,n):
        return power(x,n,one,times)

    divisors=factors(q+1)
    for b in range(q):
        a=(b,1)
        xi=extpow(a,q-1)
        if all(extpow(xi,(q+1)//d)!=one for d in divisors):
            break
    l=(q+1)//2
    check(extpow(xi,l)==(p-1,0) and extpow(xi,q+1)==one,"norm-one order")
    check(extpow(a,q+1)[1]==0 and phi[extpow(a,q+1)[0]]==-1,"nonsquare norm")
    z=one
    scale=extpow(a,q*q-1-l)
    c=[]
    for i in range(q+1):
        k,v=times((add(1,neg(z[0])),neg(z[1])),scale)
        check(v==0 and (k==0)==(i==0),"base field descent")
        c.append(phi[k])
        scale=times(scale,a)
        z=times(z,xi)
    return h,c


def fifth(row,sign):
    # Coefficient of Z^(n/2) in row(Z)^5 modulo Z^n-sign.
    n=len(row)
    acc=row
    for _ in range(4):
        out=[0]*(2*n-1)
        for j,b in enumerate(row):
            if b:
                for i,a in enumerate(acc):
                    out[i+j]+=a*b
        out.append(0)
        acc=[out[i]+sign*out[n+i] for i in range(n)]
    return acc[n//2]


def counts(p,r):
    h,c=weights(p,r)
    H,C=fifth(h,1),fifth(c,-1)
    check(H%2==C%2==1 and max(H*H,C*C)<=p**(5*r),(p,r,"parity or size"))
    return H,C,(H+C)//2


def main():
    print("p,H,C,E,H2,C2,E2,sigma2,det")
    for p in sorted(TEST+EXTRA):
        H,C,E=counts(p,1)
        if p in SQUARES:
            A,B,D=counts(p,2)
            check((A,B)==SQUARES[p],(p,A,B))
            eta=1 if p%8 in (1,3) else -1
            s=(E*E-D)//2
            check(E!=0 and E*E-D==2*eta*p*p*E,(p,E,D))
            print(p,H,C,E,A,B,D,s,eta*p**6,sep=",")
        else:
            print(p,H,C,E,"","","","","",sep=",")
    print("GEOMETRY_OK",len(TEST),len(SQUARES),len(TEST+EXTRA),sep=",")


if __name__=="__main__":
    main()
