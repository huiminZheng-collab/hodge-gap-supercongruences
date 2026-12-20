"""Original sums for Sun 2.3--2.7. Python 3.10+, standard library."""
from math import comb, isqrt
from collections import Counter
from fractions import Fraction

def require(test, msg):
    if not test:
        raise ArithmeticError(msg)

def convolution(n):
    return sum(4**k*comb(2*k,k)*comb(2*(n-k),n-k)**2 for k in range(n+1))

def table(N):
    old,g=0,1
    for n in range(N+1):
        yield g
        num=(32*n*(n+1)+12)*g-256*n*n*old
        old,(g,r)=g,divmod(num,(n+1)**2)
        require(r==0,('division',n))

def norm_x(p,d):
    for y in range(1,isqrt(p//d)+1):
        x=isqrt(p-d*y*y)
        if x*x+d*y*y==p:
            return x
    raise ValueError((p,d))

def primes(n):
    return [p for p in range(3,n+1,2) if all(p%j for j in range(2,isqrt(p)+1))]

def run():
    tally=Counter()
    G=[convolution(k) for k in range(251)]
    require(G==list(table(250)),'recurrence')
    # Corrections in the notation of the original manuscript at p=5.
    h5=comb(10,5)*G[5]*pow(64,-5,5)%5
    c5=comb(10,5)**2*comb(20,10)*pow(256,-5,5)%5
    require((h5,c5)==(1,4),'boundary')
    fac=comb(6,3)**2*comb(12,6)//25*pow(64,-3,5)%5
    require((-3*fac%5,fac)==(2,1),'R5')
    a=b=c=Fraction(0)
    t,u,v=Fraction(1),Fraction(0),Fraction(0)
    exact=last=Fraction(1)
    for i in range(5):
        a,b,c=a+t,b+u,c+v
        d=Fraction(1,2*(i+1)**2)
        f=(i-1)*(i+2)
        t,u,v=t*f*d,(u*f-3*t)*d,(v*f-3*u-t)*d
        if i<4:
            last*=Fraction((4*i+1)*(4*i+3),32*(i+1)**2)
            exact+=last
    require((a,b,c)==(0,Fraction(-65,64),Fraction(229,768)),'Taylor')
    def residue(z):
        return z.numerator*pow(z.denominator,-1,125)%125
    require((residue(exact),residue(25*c/16))==(25,75),'Taylor center')
    print('old boundary h5 c5',h5,c5,'A5 vs 25V/16 mod 125',residue(exact),residue(25*c/16))
    for p in primes(251):
        m=p*p
        def series(d,mode=0,mod=m):
            return sum(G[k]*pow(d,-k,mod)*(1 if mode==0 else comb(2*k,k)*(k if mode==1 else 1)) for k in range(p))%mod
        if p%4==1:
            x=norm_x(p,4)
            if x%4!=1:x=-x
            u=2*x-p*pow(2*x,-1,m)
            a=(-1)**(p//4)
            triple=(u,a*u,a*u)
        else:
            r=p//4
            u=p*pow(comb(2*r,r),-1,m)
            v=(-1)**r*u*pow(2,-1,m)
            triple=(u,-3*v,v)
        for d,b in zip((-16,8,32),triple):
            require(series(d)==b%m,('2.3',p,d))
            tally['2.3 evaluations']+=1
        if p>3:
            groups=[(72,576,-8,4,1,p%4==1),(48,-192,4,3,-1,p%3==1)]
            if p!=7:groups.append((63,-4032,64,7,-8,p%7 in (1,2,4)))
            for a,b,w,d,fac,split in groups:
                val=fac*(4*norm_x(p,d)**2-3*p if split else p)
                require(series(a,1)==w*series(b,1)%m==val%m,('2.4 weighted',p,a))
                tally['2.4 weighted pairs']+=1
        if p%8 in (1,3):
            x=norm_x(p,2)
            ctr=4*x*x-2*p-p*p*pow(4*x*x,-1,p**3)
        else:
            C=comb(p//4,p//8)
            ctr=m*pow(C,-2,p)*(pow(3,-1,p) if p%8==5 else -3*pow(2,-1,p))
        require(series(128,2,p**3)==ctr%p**3,('2.4 center',p))
        tally['2.4 centers']+=1
        if p in (5,7,13):
            a,b={5:(48,-192),7:(72,576),13:(63,-4032)}[p]
            print('weighted',p,(a,b),series(a,1),series(b,1))
            if p==5:
                print('weighted',p,(63,-4032),series(63,1),series(-4032,1))
        if p in (5,13):
            vals=[(65*k+8)*comb(2*k,k)**2*comb(4*k,2*k)*pow(-3969,-k,m)%m for k in range(p)]
            print('Ramanujan sum',p,vals,sum(vals)%m)
            require(sum(vals)%m==(-8*p)%m,('Ramanujan',p))
    limit=22000
    want={0,1}
    tests=[]
    for p in primes(53):
        for r in range(1,10):
            for j in [1,2,3,5,7,p]:
                n=j*p**r
                if n<=limit:
                    tests.append((25,p,r,n))
                    want.update([n,n//p])
                if j%2 and r>=2 and n<=2*limit+1:
                    tests.append((26 if p%4==3 else 27,p,r,n))
                    want.update([(n//p**i-1)//2 for i in (0,1,2)])
    G={i:g for i,g in enumerate(table(max(want))) if i in want}
    for task,p,r,n in tests:
        if task==25:
            val=G[n]-G[n//p]
            exp=2*r
        else:
            a,b,c=(G[(n//p**i-1)//2] for i in (0,1,2))
            if task==26:
                val=a-p*p*c
                exp=2*r-1
            else:
                val=a-(4*norm_x(p,4)**2-2*p)*b+p*p*c
                exp=r
        require(val%p**exp==0,(task,p,r,n))
        tally['2.'+str(task-20)+' indices']+=1
    print('original convolution 0..250 matches the exact recurrence')
    for k,v in sorted(tally.items()):print(k,v)
if __name__=='__main__':
    run()
