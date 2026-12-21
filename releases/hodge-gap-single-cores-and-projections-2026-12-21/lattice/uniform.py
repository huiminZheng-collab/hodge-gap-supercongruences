"""Universal five rows, direct finite-shift checks over odd primes >= 13."""
from fractions import Fraction as F
from math import gcd, prod
from itertools import combinations
from functools import cache

def need(b,*a):
    if not b:raise ArithmeticError(a)

def det(A):
    if not A:return 1
    return sum((-1)**j*x*det([r[:j]+r[j+1:] for r in A[1:]]) for j,x in enumerate(A[0]))

def four(m):
    return [m**3-m]+[sum(F(m,j)**r for j in range(1,m))-(m-1) for r in (1,2,3)]

def difference(m,n):
    return [z-m*x-n*y for x,y,z in zip(four(n),four(m),four(m*n))]

def rational():
    B=[difference(*v) for v in [(2,2),(2,3),(2,4)]]
    d=[det(B+[difference(*v)]) for v in [(3,3),(2,5)]]
    need(gcd(d[0].numerator,d[1].numerator)==1)
    print('determinants',*d)

def five(m,p):
    q=(pow(m,p-1,p*p)-1)//p
    return [(-m*q)%p,(m**3-m)%p]+[(sum(pow(m*pow(j,-1,p),r,p) for j in range(1,m))-(m-1))%p for r in (1,2,3)]

def counts(p,s):
    idx=[2,3,4,5,6,8,9,10,p-1]
    J,V=next((j,v) for j in combinations(idx,5) if (v:=list(map(list,zip(*(five(m,p) for m in j))))) and det(v)%p)
    b=[2,s,-4,8,-40]
    coef=[det([r[:i]+[t]+r[i+1:] for r,t in zip(V,b)])*pow(det(V),-1,p)%p for i in range(5)]
    c=[0,0]+[(p-1)*(1+((-1-sum(t for m,t in zip(J,coef) if m%k==0))%p)) for k in range(2,p)]
    return c

@cache
def ratios(m,p):
    # For one primitive orbit recover phi_b(0), phi_b(p) by direct products.
    J=[j for j in range(1,m) if gcd(j,m)==1]
    q=p**3
    r=1;out=[1]
    for i in range(p+1):
        r*=F(prod(j+m*i for j in J),(m*(i+1))**len(J))
        if i in (0,p-1,p):out.append(r)
    f=lambda x:x.numerator*pow(x.denominator,-1,q)%q
    return f(out[1]),f(out[2]/out[1]),f(out[3]/out[1])

def delta(c,p):
    q=p**3
    g,u,v=[prod(pow(r,t,q) for r,t in zip(row,c[2:]))%q for row in zip(*(ratios(m,p) for m in range(2,p)))]
    # f_2=2, g_2=-2 modulo p.
    d=(u-1-v+g-4*p*p)*pow(2,-1,q)-2*p
    need(d%(p*p)==0)
    return d//(p*p)%p

def check(c,p,s):
    def mul(A,B):
        return [sum(A[j]*B[k-j] for j in range(k+1))%p for k in range(4)]
    def power(A,n):
        R=[1,0,0,0]
        while n:
            if n&1:R=mul(R,A)
            A=mul(A,A);n//=2
        return R
    D=[0]*p
    for m in range(2,p):
        for j in range(1,m):
            if gcd(m,j)==1:D[j*pow(m,-1,p)%p]+=c[m]
    f=[1,0,0,0];g=[1,0,0,0]
    for a in range(2,p):
        for j in range(1,a): f=mul(f,power([1,pow(j,-1,p),0,0],D[a]%p))
        g=mul(g,power([a,1-a,a-1,1-a],D[a]%(p*(p-1))))
    g=mul(f,g)
    K=sum(pow(i,-2,p*p) for i in range(1,p))%(p*p)//p
    b=(8-K*s)*pow(6,-1,p)%p
    need(f==[1,2,2,b] and g==[1,p-2,p-2,(b-8)%p],p,s,f,g,b)
    return (f[3]+g[3])%p

if __name__=='__main__':
    rational()
    for p in (13,17,19,23,29,31,37,41,43,47):
        K=sum(pow(i,-2,p*p) for i in range(1,p))%(p*p)//p
        c=counts(p,0);q3=check(c,p,0)
        need(q3 and c[-1]>=p-1)
        d=delta(c,p)
        c[2]+=p*(p-1)
        dd=delta(c,p)
        need((dd-d)*2%p==1)
        print(p,'K',K,'q3',q3,'delta',d,'after O2',dd)
        if K:
            s=-16*pow(K,-1,p)%p
            need(check(counts(p,s),p,s)==0)
    print('PASS')
