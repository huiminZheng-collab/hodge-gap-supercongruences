"""Separate reconstruction of the 13-adic affine rows from factorial identities."""
from math import factorial,gcd,prod
from fractions import Fraction
from functools import cache

def need(ok):
    if not ok:raise ArithmeticError()
p=13
Q=p**6
C=[36,1260,162,10,4,14,0,0,0,0,0]

@cache
def true_orbit(m,n):
    if m==1:return Fraction(1)
    # All fractions a/m contribute (mn)!/((n!)^m m^(mn)).
    # Separate primitive factors by recursion over proper divisors.
    return Fraction(factorial(m*n),factorial(n)**m*m**(m*n))/prod(
        true_orbit(j,n) for j in range(1,m) if m%j==0)

@cache
def pweight(m,t,b):
    a=true_orbit(m,p*t+b)/true_orbit(m,t)
    return a.numerator*pow(a.denominator,-1,Q)%Q

def V(mults):
    values=[]
    for t in range(6):
        v=[prod(pow(pweight(m,t,b),c,Q) for m,c in enumerate(mults,start=2))%Q for b in (0,1)]
        values.append([pow(t,i,Q) for i in range(6)]+[sum(v[b]*pow(p*t+b,j,Q) for b in (0,1))%Q for j in range(5)])
    for j in range(6):
        w=pow(values[j][j],-1,Q)
        values[j]=[x*w%Q for x in values[j]]
        for i in range(6):
            if i!=j:
                w=values[i][j]
                values[i]=[(a-w*b)%Q for a,b in zip(values[i],values[j])]
    need(all(x%p**i==0 for i,r in enumerate(values) for x in r[6:]))
    return [[x//p**i for x in r[6:]] for i,r in enumerate(values[:5])]

def profile(c):
    v=V(c)
    q=[r[0] for r in v]
    a=v[1]
    x,y,z=[a//p%p for a in q[1:4]]
    t=(a[1]//p-7*x)%p
    d=(a[2]//p-2*(a[1]//p)+7*x)%p
    w=q[4]%p
    return [x,y,z,t,d,w]

def det(A):
    if not A:return 1
    return sum((-1)**j*x*det([r[:j]+r[j+1:] for r in A[1:]]) for j,x in enumerate(A[0]))

if __name__=='__main__':
    V0=V(C)
    print('V mod 169',[[x%169 for x in r] for r in V0])
    for k in (2,3,4): need(det([r[:k] for r in V0[:k]])%p==0)
    base=profile(C)
    need(base==[0,0,8,8,12,1])
    cols=[[ (a-b)%p for a,b in zip(profile([t+156*int(i==j) for i,t in enumerate(C)]),base)] for j in range(11)]
    print('base',base)
    for r in zip(*cols):print(r)
    import itertools
    for J in itertools.combinations(range(11),4):
        A=[[cols[j][i] for j in J] for i in (0,1,2,4)]
        h=det(A)%p
        if h:
            print('active denominators',tuple(j+2 for j in J),'det',h)
            break
    else:raise ArithmeticError()
    print('PASS')
