"""Independent integer certificate for a nonlinear family at 13.
No import from twist.py. Uses Möbius factorials, forward differences,
powers of the truncated transfer, and an explicit triangular conjugacy.
"""
from fractions import Fraction
from math import factorial, prod
from itertools import product

p=13
N=4
M=p**N
k=3
n=N+k-1
Q=p**n

def need(b,*args):
    if not b:raise ValueError(args)

def matrix(A,B):
    return [[sum(a*b for a,b in zip(r,c)) for c in zip(*B)] for r in A]

def det(A):
    if len(A)==0:return 1
    return sum((-1)**i*a*det([r[:i]+r[i+1:] for r in A[1:]]) for i,a in enumerate(A[0]))

def reduce(v,L):
    f=Fraction(v)
    need(f.denominator%p)
    return f.numerator*pow(f.denominator,-1,L)%L

def weight(t,b,m):
    # m is prime, A_m(j)=(mj)!/((j!)^m m^(mj)).
    j=p*t+b
    x=Fraction(factorial(m*j)*factorial(t)**m,
               factorial(m*t)*factorial(j)**m*m**(m*(j-t)))
    return reduce(x,Q)

X=[[prod(pow(weight(t,b,m),156*r,Q) for m,r in [(3,1),(5,2),(7,167),(11,112)])%Q
    for b in range(p)] for t in range(n)]
need(all(a==0 for row in X for a in row[2:]))

def transfer(z):
    # Polynomial interpolation in the falling factorial basis.
    B=[[0]*n for i in range(n)]
    for j in range(n):
        values=[sum(pow(X[t][b],z,Q)*(p*t+b)**j for b in range(2))%Q for t in range(n)]
        poly=[1]
        for h in range(n):
            c=values[0]*pow(factorial(h),-1,Q)
            for i,u in enumerate(poly):B[i][j]=(B[i][j]+c*u)%Q
            values=[(b-a)%Q for a,b in zip(values,values[1:])]
            poly=[u-h*v for u,v in zip([0]+poly,poly+[0])]
    need(all(not any(a%p**i for a in r) for i,r in enumerate(B)))
    return B

def quotient(B):
    # Top rows of B^N, re-normalized by their leading square.
    W=B[:k]
    for _ in range(N-1):W=matrix(W,B)
    A=[r[:k] for r in W]
    V=[r[k:] for r in W]
    d=det(A)
    need(d%p**(N*k*(k-1)//2+1) and d%p**(N*k*(k-1)//2)==0)
    H=[[reduce(Fraction(det([r[:j]+[v]+r[j+1:] for r,v in zip(A,c)]),d),M)
        for c in zip(*V)] for j in range(k)]
    Y=matrix(H,B[k:])
    D=[[(a+b)//p**i%M for a,b in zip(r,s)] for i,(r,s) in enumerate(zip(B[:k],Y))]
    D0=[r[:k] for r in D]
    need(all(not any((a-b)%M for a,b in zip(r,s)) for r,s in zip(matrix(D0,H),[r[k:] for r in D])))
    return D0

def certify(D,uvw):
    u,v,w=uvw
    P=[[1,u,v],[0,1,w],[0,0,1]]
    J=[[1,-p*u,p*p*(u*w-v)],[0,1,-p*w],[0,0,1]]
    F=[[a%M for a in r] for r in matrix(matrix(J,D),P)]
    need(all(not F[i][j] for i in range(3) for j in range(i+1,3)))
    need(all(F[i][i]%p==2 for i in range(3)))
    return [F[1][0],F[2][0],F[2][1]]

R=[[0,0,0]]
for z,P in [(1,(18076,20371,11985)),(2,(8781,5499,6577)),(3,(28047,14794,9957)),(6,(162,16315,15703))]:
    B=transfer(z);D=quotient(B);f=certify(D,P)
    if z<=3:R.append(f)
    if z==6:
        A=[[x//p**i%M for x in r[:k]] for i,r in enumerate(B[:k])]
        need(A[2][0]%p**3==0 and D[2][0]%p**3==507)
        need([a%p**3 for a in f]==[0,507,845])
    print('t',z,'D',D,'lower',f)
for i in range(1,4):
    R=[[(b-a)%M for a,b in zip(r,s)] for r,s in zip(R,R[1:])]
    print('order',i,'difference',R[0])
    need(R[0]==[[19773,2028,9295],[6591,1859,6591],[0,0,0]][i-1])
print('PASS')
