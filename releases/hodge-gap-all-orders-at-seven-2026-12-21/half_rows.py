"""Two independent evaluations for the ordinary all-half family at seven.

Only the standard library is needed. The formal computation uses unit
products and the direct computation uses all seven binomial-ratio digits.
"""
from functools import cache
from math import comb, factorial, gcd
from fractions import Fraction

P=7
M=P**2
N=8
K=9
HIGH=P**10


def mul(f,g):
    return tuple(sum(f[j]*g[i-j] for j in range(i+1))%M for i in range(N))


def power(f,d):
    g=(1,)+(0,)*(N-1)
    while d:
        if d%2:
            g=mul(g,f)
        f=mul(f,f)
        d//=2
    return g


def block(n):
    g=(1,)+(0,)*(N-1)
    for j in range(1,n+1):
        if j%P:
            g=mul(g,(1,pow(j,-1,M))+(0,)*(N-2))
    return g


def centered():
    # t=5, with the final short block through (49-1)/2.
    f=mul(block(24),power(block(48),(7**3-1)//2))
    h=mul(mul(f,(pow(2,-1,M),1)+(0,)*(N-2)),tuple((-1)**i for i in range(N)))
    def shift(g):
        c=-7*pow(4,-1,M)
        return tuple(sum(g[j]*comb(j,i)*c**(j-i) for j in range(i,N))%M for i in range(N))
    return shift(f),shift(h)


A,B=centered()


def formal(d):
    a,b=power(A,d),power(B,d)
    c=-3*pow(2,-1,M)
    def q(i,j):
        return 2*sum(comb(j,l)*(a[i-l]*c**(j-l)+b[i-l]*(c+1)**(j-l))
                     for l in range(min(j,i)+1))%M
    return q


@cache
def weight(n,b):
    j=7*n+b
    x=Fraction(comb(2*j,j)*4**n,comb(2*n,n)*4**j)
    assert gcd(x.denominator,7)==1
    return x.numerator*pow(x.denominator,-1,HIGH)%HIGH


def lagrange(i):
    # (K-1)! times the Lagrange polynomial of node i+1/4.
    f=[(-1)**(K-1-i)*comb(K-1,i)]
    for j in range(K):
        if i!=j:
            c=j+pow(4,-1,HIGH)
            f=[(a-c*b)%HIGH for a,b in zip([0]+f,f+[0])]
    return f


L=[lagrange(i) for i in range(K)]
assert factorial(K-1)%7==0 and factorial(K-1)%49


@cache
def direct(d):
    W=[[pow(weight(n,b),d,HIGH) for b in range(7)] for n in range(K)]
    @cache
    def values(j):
        return [sum(w*pow(7*n+b+pow(4,-1,HIGH),j,HIGH) for b,w in enumerate(row))%HIGH
                for n,row in enumerate(W)]
    @cache
    def q(i,j):
        v=sum(l[i]*w for l,w in zip(L,values(j)))%HIGH
        assert v%7**(i+1)==0
        return v//7**(i+1)*pow(factorial(K-1)//7,-1,M)%M
    return q


def row(q):
    def D(i,j):
        return (q(i,j)-q(i,0)*q(0,j)*pow(q(0,0),-1,M))%M
    return [q(2,0),q(4,0),D(2,2),D(2,4),D(4,2),D(4,4),D(2,6),D(4,6)]


def main():
    print("A,B mod (49,Y^7)",A[:7],B[:7])
    for n in range(8,302,2):
        f,g=formal(n),direct(n)
        for i in (0,2,4,6):
            for j in (0,2,4,6):
                assert f(i,j)==g(i,j),(n,i,j,f(i,j),g(i,j))
        assert row(f)==row(g)
    print("All 147 even classes: two methods agree on rows and columns 0,2,4,6 modulo 49")
    print("d mod 42  Q2 Q4 D22 D24 D42 D44 mod 7")
    remaining=[]
    for d in range(2,43,2):
        v=[x%7 for x in row(formal(d))[:6]]
        print(d%42,*v)
        q,r,x,b,c,y=v
        if d%7==0:
            assert not q and x
        elif q*x:
            pass
        elif q*b*c:
            assert x==0
        else:
            remaining.append(d)
    assert remaining==[4,6,8]
    print("d mod 294  Q2 Q4 D22 D24 D42 D44 D26 D46 mod 49")
    deep=[]
    for d0 in remaining:
        for d in range(d0,294,42):
            val=row(formal(d))
            print(d,*val)
            q,r,x,b,c,y,w,f=val
            if d0==4:
                assert x%7==b%7==0 and c%7
                if q*x:
                    continue
            elif q:
                assert x%7 and q%7==0
                continue
            deep.append(d)
    assert deep==[172,214,6,260]
    for d in deep:
        q,r,x,b,c,y,w,f=row(formal(d))
        if d==214:
            assert x==0 and b==21 and c%7==1 and q==14
            print("214: two-step diagonal",b//7*c%7)
        elif d==172:
            assert x==7 and b==14 and w%7==0 and q==0 and r%7 and c%7
            mu=b//7*pow(x//7,-1,7)%7
            assert mu==2 and (y-mu*c)%7==5
            print("172: mu4, D'44 mod 7",mu,(y-mu*c)%7)
        else:
            assert q==0 and x%7 and f%7==0 and c and c%7==0 and r and r%7==0
            mu=b*pow(x,-1,7)%7
            assert (mu,((y-mu*c)%49)//7)==((1,2) if d==6 else (6,3))
            print(d,"mu4, D'44/7 mod 7",mu,((y-mu*c)%49)//7)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    main()
