"""Separate one-variable check when only halves and denominators 6,12 occur."""
from fractions import Fraction
from functools import cache
from math import factorial, prod


def check(b,*args):
    if not b:
        raise ArithmeticError(args)


def v(n):
    k=0
    while n%5==0:
        n//=5
        k+=1
    return k


@cache
def row(m,u):
    primes={2:(2,),6:(2,3),12:(2,3)}[m]
    phi={2:1,6:2,12:4}[m]
    if u==1:
        M=m**phi*prod(p**(phi//(p-1)) for p in primes)
        N=20
        z,r=divmod(pow(M,4*5**N,5**(2*N+1))-1,5**(N+1))
        check(not r)
        return z
    return (m**u//prod(p**u for p in primes))*prod(p**u-1 for p in primes)-phi


def obstruction(a,k,phase):
    # The core is (a-k) copies of O6 and k copies of O12.
    q=[1]
    for c in [1]*(a-k)+[3]*k:
        q=[(x*c+y)%5 for x,y in zip(q+[0],[0]+q)]
    def lam(j):
        return (3**(phase+2*k)+3**a*2**j)%5
    def core(u):
        return (a-k)*row(6,u)+k*row(12,u)
    mod=5**a
    x=(mod//5*lam(0)*q[1]-core(1))*pow(row(2,1),-1,mod)%mod
    def can_cross(j,i):
        u=i-j
        target=lam(j)*q[i]%5
        if u%2==0:
            return target==0
        if u==1:
            loss,rho=1,-1
        elif u%4==1:
            loss=u-1-v(u-1)-v(u)
            rho=pow((u//5**v(u))*((u-1)//5**v(u-1)),-1,5)
        else:
            loss=u-v(u)
            rho=-2*pow(u//5**v(u),-1,5)
        N=a-j-loss
        check(1<=N<a,(a,j,i,u,N))
        return (rho*(x*row(2,u)+core(u))+target*5**N)%5**(N+1)==0
    edges=[(j,i) for i in range(1,a) for j in range(i) if not can_cross(j,i)]
    labels=[m for m in range(1,1<<a,4) if all(((m>>i)^(m>>j))%2==0 for j,i in edges)]
    return x,edges,labels



@cache
def term(m,n):
    residues={2:(1,),6:(1,5),12:(1,5,7,11)}
    return Fraction(1)*prod(Fraction(m*t+u,m*(t+1)) for t in range(n) for u in residues[m])


@cache
def digit(m,n,b):
    val=term(m,5*n+b)/term(m,n)
    return val.numerator*pow(val.denominator,-1,5**8)%5**8


def column(x,k,j):
    # Raw rational samples followed by Newton interpolation through degree seven.
    mod=5**8
    exps=((2,x),(6,4-k),(12,k))
    samples=[]
    for n in range(8):
        samples.append(sum((5*n+b)**j*prod(pow(digit(m,n,b),v,mod)
                                           for m,v in exps) for b in range(5))%mod)
    coeff=[Fraction(0)]*8
    falling=[1]
    for h in range(8):
        for i,value in enumerate(falling):
            coeff[i]+=Fraction(samples[0]*value,factorial(h))
        samples=[y-z for y,z in zip(samples[1:],samples)]
        falling=[y-h*z for y,z in zip([0]+falling,falling+[0])]
    check(all(v.denominator%5 and v.numerator%5**min(i,6)==0 for i,v in enumerate(coeff)))
    return [v.numerator*pow(v.denominator,-1,5**6)%5**6 for v in coeff]


def fourth(k,phase,x):
    x0=next(n for n in range(x,x+2500,625) if n%4==phase)
    check(x0>=123)
    values=[]
    for n in (x0,x0+2500):
        u={j:column(n,k,j) for j in (0,1,4)}
        check(u[4][3]%625==0)
        h34=u[4][3]//125%25
        out=[]
        for i in (2,3):
            r=[]
            for j in (0,1):
                y=(u[j][i]+(h34*u[j][4] if i==3 else 0))%5**6
                check(y%625==0)
                r.append(y//625)
            out.append(r)
        values.append((h34,out))
    check(values[0]==values[1] and any(all(row) for row in values[0][1]))
    print("a4",k,phase,x,x0,*values[0])


if __name__=='__main__':
    remaining=[]
    for a in range(4,16):
        fails=[]
        for k in range(1,a):
            for phase in range(4):
                x,edges,labels=obstruction(a,k,phase)
                if labels:
                    fails.append((a,k,phase,x,labels))
        print(a,"phase tests",4*(a-1),"words",4*(a-1)*2**(a-2),"passing",fails)
        remaining+=fails
    check(remaining==[(4,1,3,123,[13]),(4,2,1,271,[13]),
                      (4,3,0,169,[1,9]),(4,3,3,294,[5,13])])
    for _,k,p,x,_ in remaining:
        fourth(k,p,x)
    print("All mixed O6 and O12 cases from 4 to 15 excluded.")
