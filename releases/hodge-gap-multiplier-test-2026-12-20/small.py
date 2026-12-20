"""Exact rising factorials and interpolation, extracted from the descent notes."""
from math import prod, gcd, factorial
from fractions import Fraction as Q

def need(ok,*msg):
    if not ok:
        raise ArithmeticError(msg)

def vp(a,p):
    if a==0:
        return 10**7
    n=0
    while a%p==0:
        n+=1
        a//=p
    return n

def alphas(D):
    return [Q(i,m) for m in D for i in range(1,m) if gcd(i,m)==1]

def mat(alpha,p,n):
    # U modulo p^n on rows/columns 0..n-1 by integer node interpolation.
    M=p**n
    G=M*p**vp(factorial(n-1),p)
    A=[Q(1)]
    for k in range(n*p-1):
        A.append(A[-1]*prod((a+k)/(k+1) for a in alpha))
    values=[[0]*n for _ in range(n)]
    for i in range(n):
        for b in range(p):
            z=p*i+b
            f=A[z]/A[i]
            t=f.numerator*pow(f.denominator,-1,G)%G
            for col in values:
                col[i]=(col[i]+t)%G
                t=t*z%G
    U=[[0]*n for _ in range(n)]
    basis=[1]
    for j in range(n):
        f=factorial(j)
        D=p**vp(f,p)
        inv=pow(f//D,-1,M)
        for k,col in enumerate(values):
            need(col[0]%D==0,'Newton guard')
            coeff=(col[0]//D)*inv%M
            for i,u in enumerate(basis):
                U[i][k]=(U[i][k]+coeff*u)%M
            values[k]=[(b-a)%G for a,b in zip(col,col[1:])]
        basis=[a-j*b for a,b in zip([0]+basis,basis+[0])]
    need(all(v%p**i==0 for i,row in enumerate(U) for v in row),'row divisibility')
    return U
