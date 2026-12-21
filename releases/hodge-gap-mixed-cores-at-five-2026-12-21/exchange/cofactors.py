"""Cofactor check independent of the center and direction computations."""
from check_all import coeff, order, need, C
from math import gcd
A=[[coeff(m,u)%625 for m in (2,3,4)] for u in (1,3,5)]
need(A==[[161,28,483],[6,24,54],[30,240,365]],A)
def cof(i,j):
    (a,b),(c,d)=[[v for t,v in enumerate(r) if t!=j] for s,r in enumerate(A) if s!=i]
    return (-1)**(i+j)*(a*d-b*c)%625
D=sum(A[0][k]*cof(0,k) for k in range(3))%625
R=[[cof(i,j) for i in range(3)] for j in range(3)]
R.append([(x+y)%625 for x,y in zip(R[1],R[2])])
V=[[order(t)-order(D) for t in row] for row in R]
print('A mod 625',A,'det',D)
print('cofactor rows mod 625',R,'valuation table',V)
need(D==600 and R[-1]==[150,225,400] and V==[[0,0,-1],[-1,0,-2],[-1,0,-2],[0,0,0]])
n=[0]*5
for m in C:
    for i in range(1,m):
        if gcd(i,m)==1:n[i*pow(m,-1,5)%5]+=1
need(n==[20,20,19,20,19],n)
print('core residue counts',n)
print('PASS')
