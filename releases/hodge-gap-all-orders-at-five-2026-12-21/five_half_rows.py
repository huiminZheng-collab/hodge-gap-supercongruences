"""Check five-half.md by two methods using the Python standard library.

The first works with the unit product and truncated formal series.
The second uses normalized binomial ratios and interpolation in y.
"""

if not __debug__:
    raise RuntimeError("Run without Python optimization or use replay.py")

from fractions import Fraction
from math import comb, factorial
from functools import lru_cache

P = 125
N = 11
L = 12
HI = 5**(L+2)
assert factorial(L-1)%25==0 and factorial(L-1)%125


def mul(a,b):
    a = list(a)+[0]*(N-len(a))
    b = list(b)+[0]*(N-len(b))
    return [sum(a[j]*b[i-j] for j in range(i+1))%P for i in range(N)]


def power(a,n):
    x=[1]
    while n:
        if n&1:
            x=mul(x,a)
        a=mul(a,a)
        n//=2
    return x+[0]*(N-len(x))


def unit_block(end):
    g=[1]
    for j in range(1,end+1):
        if j%5:
            g=mul(g,[1,pow(j,-1,P)])
    return g


def centered_weights():
    g=mul(unit_block(62),power(unit_block(124),(5**5-1)//2))
    shift=-5*pow(4,-1,P)
    u=[sum(comb(j,i)*shift**(j-i)*g[j] for j in range(i,N))%P for i in range(N)]
    v=mul(mul(u,[shift+pow(2,-1,P),1]),[(-1)**i*pow(1+shift,-1-i,P) for i in range(N)])
    assert u[:9]==[121,94,48,40,43,57,4,85,41]
    assert v[:9]==[113,0,18,0,94,0,34,0,33]
    return u,v


U,V=centered_weights()


def formal(d):
    a,h=power(U,d),power(V,d)
    l=2*a[0]*pow(2*a[0]+h[0],-1,P)%P
    def q(i,j=0):
        return (2*sum(comb(j,k)*(-1)**k*a[i-k] for k in range(min(i,j)+1))
                +(h[i-j] if i>=j else 0))%P
    def D(i,j):
        return (q(i,j)-q(i)*l)%P
    return q,D


@lru_cache(None)
def ratio(n,j):
    t=5*n+j
    r=Fraction(comb(2*t,t)*4**n,comb(2*n,n)*4**t)
    return r.numerator*pow(r.denominator,-1,HI)%HI


def interpolation_basis():
    polys=[[Fraction(1)]]
    for i in range(1,L):
        prev=polys[-1]
        c=Fraction(1,4)+i-1
        polys.append([(x-c*y)/i for x,y in zip([0]+prev,prev+[0])])
    return polys


BASE=interpolation_basis()


def direct(d):
    @lru_cache(None)
    def q(i,j=0):
        values=[sum(pow(ratio(n,k),d,HI)*pow(5*n+k+pow(4,-1,HI),j,HI)
                    for k in range(5))%HI for n in range(L)]
        x=Fraction(0)
        for degree in range(L):
            if degree>=i:
                x+=BASE[degree][i]*values[0]
            values=[b-a for a,b in zip(values,values[1:])]
        assert x.denominator%5 and x.numerator%5**i==0
        return (x.numerator//5**i)*pow(x.denominator,-1,P)%P

    def D(i,j):
        return (q(i,j)-q(i)*q(0,j)*pow(q(0),-1,P))%P
    return q,D


def record(d,spec):
    a,f=formal(d)
    b,g=direct(d)
    out=[]
    for i,j,p in spec:
        x=a(i) if j==0 else f(i,j)
        y=b(i) if j==0 else g(i,j)
        assert (x-y)%p==0,(d,i,j,p,x,y)
        out.append(x%p)
    return out


def first():
    print('Table 8')
    spec=[(i,j,5) for i,j in ((2,0),(4,0),(2,2),(2,4),(4,2),(4,4))]
    for d in range(20):
        if d%4!=1:
            print(d,*record(d if d>=7 else d+20,spec))


def second():
    print('Table 9')
    spec=[(i,j,25) for i,j in ((2,0),(2,2),(2,4),(4,2),(4,4))]
    spec+=[(i,j,5) for i,j in ((2,6),(6,2),(4,6))]
    for x in (3,4,6):
        for d in range(x,100,20):
            print(d,*record(d if d>=7 else d+100,spec))
    small=record(6,spec[:5]+[(4,6,5)])
    assert small==[0,1,21,10,15,0]


def third():
    print('Q2 mod 125')
    row=[record(d,[(2,0,125)])[0] for d in range(63,500,100)]
    print(*row)
    assert row==[100,25,75,0,50]
    print('Table 11')
    mat=[]
    for i in (2,4,6,8):
        m=125 if i==2 else 25
        row=record(263,[(i,j,m) for j in (2,4,6,8)])
        print(i,*row)
        mat.append(row)
    assert mat==[[40,20,35,13],[19,22,6,0],[1,13,0,19],[3,19,8,0]]
    mu4=mat[0][1]//5*pow(mat[0][0]//5,-1,25)%25
    mu6=mat[0][2]//5*pow(mat[0][0]//5,-1,5)%5
    p_mu8=mat[0][3]*pow(mat[0][0]//5,-1,5)%5
    assert (mu4,mu6,p_mu8)==(13,4,1)
    assert [(r[1]-r[0]*mu4)%25 for r in mat[1:]]==[0,0,5]
    assert [(r[2]-r[0]*mu6)%5 for r in mat[1:]]==[0,1,1]
    assert -mat[1][0]*p_mu8%5==1


if __name__=='__main__':
    first()
    second()
    third()
    print('both methods agree')
