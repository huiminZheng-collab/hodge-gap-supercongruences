"""Exact evaluation of the primitive four-term error at p=13.
No common arithmetic code with the public package. Standard Python 3.9+.
"""
from math import comb

p=13
E=-231
eta=-1
theta=eta*p**2
precision=25
modulus=p**precision


def valuation(x):
    if not x:
        return precision
    h=0
    while not x%p:
        h+=1
        x//=p
    return h


def check(ok,obj):
    if not ok:
        raise RuntimeError(obj)


def make_samples(length):
    targets={}
    for m in range(1,length+1):
        for kind in ("S","F"):
            if kind=="F" and not m&1:
                continue
            for i in range(4):
                n=m*p**i
                stop=n if kind=="S" else (n+1)//2
                targets[stop]=None
    # Update the valuation and the unit separately.
    h=0
    u=1
    s=0
    for k in range(max(targets)):
        if k:
            a,b=1-2*k,2*k
            r,t=valuation(a),valuation(b)
            h+=r-t
            u=u*(a//p**r)*pow(b//p**t,-1,modulus)%modulus
        check(h>=0,k)
        s=(s+pow(p**h*u,5,modulus))%modulus
        if k+1 in targets:
            targets[k+1]=s
    return targets


def endpoint(m,kind):
    h=kind=="F"
    j=(m-1)//2 if h else m
    b=comb(2*j,j)**5*(-1)**j*m**5
    d=1024**j*(32 if h else 1)
    return b,d


def residue(table,m,kind):
    h=kind=="F"
    a,b,c,d=[table[(m*p**i+1)//2 if h else m*p**i] for i in range(4)]
    y=(d-E*c+theta*E*b-eta*p**6*a)%modulus
    num,den=endpoint(m,kind)
    k=valuation(num)
    if k+11>=precision:
        return None
    check(y%p**(11+k)==0,(m,kind))
    M=p**(precision-k-11)
    return (-y//p**(11+k)*den*pow(num//p**k,-1,M))%M,precision-k-11


def integer_check(table):
    # A second computation using ordinary integer binomial coefficients.
    c=1
    t=0
    inv=pow(1024,-1,modulus)
    for k in range(4*p**3):
        t=(t+pow(c,5,modulus)*pow(-inv,k,modulus))%modulus
        if k+1 in table:
            check(table[k+1]==t,("direct",k+1))
        c=c*(4*k+2)//(k+1)


def main():
    table=make_samples(57)
    integer_check(table)
    data={}
    for m in range(1,58):
        for kind in ("S","F"):
            if kind=="F" and not m&1:
                continue
            pair=residue(table,m,kind)
            check(pair is not None,(m,kind,"insufficient precision"))
            v,d=pair
            check(v%p==0 and d>=9,("precision",m,kind,d))
            x=m if kind=="S" else -m*pow(2,-1,modulus)%modulus
            data[m,kind]=(x,v)
            if (kind=="S" and m in (1,2,4,56)) or (kind=="F" and m==57):
                print("POINT",m,kind,v%p**5,11+valuation(v),sep=",")
    check([data[j,"S"][1]%p**4 for j in (1,2,4)]==[21073,6500,21801],"points")
    # The polynomial truncation of Z_q / p^12 mod p^8 has degree at most 8.
    # Interpolate at 1,...,9, whose differences are p-adic units.
    M=p**8
    vals=[data[j,"S"][1]//p for j in range(1,10)]
    def value(x):
        result=0
        for j,u in enumerate(vals,1):
            for i in range(1,10):
                if j!=i:
                    u=u*(x-i)*pow(j-i,-1,M)%M
            result+=u
        return result%M
    for x,v in data.values():
        check(value(x)==v//p%M,("interpolation",x))
    root=0
    for i in range(8):
        lifts=[root+k*p**i for k in range(p) if value(root+k*p**i)%p**(i+1)==0]
        check(len(lifts)==1,("lift",i))
        root=lifts[0]
        print("ROOT",i+1,p**(i+1),root,sep=",")
    for x,v in data.values():
        check(valuation(x-root)==valuation(v)-1 and valuation(v)<=8,("valuation",x))
    print("BOUNDARY_OK",len(data),root,sep=",")


if __name__=="__main__":
    main()
