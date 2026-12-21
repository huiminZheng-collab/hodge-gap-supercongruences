"""Finite orbit enumeration, two digits at 5 and the W=0 crossings."""
from math import gcd, prod
from functools import cache
from collections import Counter


def check(b,*args):
    if not b:
        raise ArithmeticError(args)


@cache
def census():
    data=[]
    for m in range(6,3600):
        if m%5==0:
            continue
        a=sum(gcd(i,m)==1 for i in range(1,1+m//5))
        for k in range(1,15//a+1):
            if k*a>=2:
                data.append((k*a,m,k))
    return sorted(data)


def coefficients(m,k):
    units=[i for i in range(1,m) if gcd(i,m)==1]
    W=k*sum(i*pow(m,-1,5)%5==4 for i in units)
    Q=[1]
    for i in units*k:
        if i%5==0:
            c=(i//5)*pow(m,-1,25)%25
            Q=[(u*c+v)%25 for u,v in zip(Q+[0],[0]+Q)]
    return W,Q


def support(a,Q):
    if Q[2]%5:
        return None
    indices=[i for i in range(3,a) if Q[i]%5]
    if len({i%2 for i in indices})>1:
        return None
    return max(indices,default=0)


def two_digits(a,h,X,Q):
    if a>=4 and (Q[2]+5*(X-a)*Q[1])%25:
        return False
    if h and h%2==0 and Q[3]%25:
        return False
    if h>=5 and h%2 and (Q[4]-5*a*Q[3])%25:
        return False
    return True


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
    # The two endpoints k=0,a of the W=0 calculation.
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
        if u>5:
            return True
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




def main():
    data=census()
    small=[]
    large=[]
    zeros=[]
    counts=Counter()
    for a,m,k in data:
        counts[a]+=1
        if a==2:
            continue
        W,Q=coefficients(m,k)
        check(len(Q)==a+1,a,m,k,Q)
        if W==0:
            zeros.append((a,m,k))
        h=support(a,Q)
        if h is None:
            continue
        for w in range(5):
            if w and (a>=8 or h):
                continue
            if w==1 and W<=1:
                small.append((a,m,k,W))
            X=(2*w)%5
            if two_digits(a,h,X,Q):
                large.append((a,m,k,h,w))
    print('a and number of cores',sorted(counts.items()),sum(counts.values()))
    check(zeros==[(k,m,k) for k in range(3,16) for m in (6,12)],zeros)
    check(small==[(5,6,5,0),(5,12,5,0)],small)
    print('W=1 after first digit',small)
    print('W>=2 after two digits',large)
    check(large==[(5,m,1,0,0) for m in (29,46,52)]+[(10,42,5,5,0)],large)
    W,Q=coefficients(42,5)
    check(W==10 and Q[5:7]==[18,5],W,Q)
    print('row 6',Q,[(Q[6]+5*(j-10)*Q[5])%25 for j in (0,5)])
    for a in range(6,16):
        for k in (0,a):
            for phase in range(4):
                x,edges,labels=obstruction(a,k,phase)
                check(not labels,(a,k,phase,x,edges,labels[:4]))
        print('W=0',a,8*(1<<(a-2)),'words tested, none left')
    check(row(6,1)%125==100)
    print('PASS')


if __name__=='__main__':
    main()
