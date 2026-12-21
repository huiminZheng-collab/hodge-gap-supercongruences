"""Independent sample of the remaining class, by scaled digit interpolation."""
from math import gcd,prod
from fractions import Fraction as F
from functools import cache
M=7**12

@cache
def weight(m,z,b):
    unit=1
    for j in range(1,m):
        if gcd(j,m)>1:continue
        for k in range(7*z+b):
            c=j+m*k
            if c%7 or k>=7*z:
                unit=unit*c*pow(m,-1,M)%M
            if (k+1)%7:
                unit=unit*pow(k+1,-1,M)%M
    return unit

def interp(arr):
    row=[F(1)]
    ans=[0]*len(arr)
    for j in range(len(arr)):
        v=arr[0]
        arr=[u-t for t,u in zip(arr,arr[1:])]
        for i,b in enumerate(row):ans[i]+=v*b
        row=[(t-j*u)/(j+1) for t,u in zip([F(0)]+row,row+[F(0)])]
    return [int(v.numerator*pow(v.denominator,-1,M)%M) for v in ans]

def actual(y):
    L=list(zip(range(2,7),y))+[(18,1),(20,2)]
    counts=[sum(n for m,n in L for j in range(1,m) if gcd(j,m)==1 and j*pow(m,-1,7)%7==i) for i in range(7)]
    if (counts[2]+2*counts[4])%6!=3:return
    assert all(x%49==0 for x in counts[2:])
    X=[[prod(pow(weight(m,z,b),n,M) for m,n in L)%M for b in range(7)] for z in range(9)]
    def row(j):
        return interp([sum(w*(7*z+b)**j for b,w in enumerate(ar)) for z,ar in enumerate(X)])
    a=row(0)
    g=[0]+[x//343 for x in a[1:]]
    assert all(x%343==0 for x in a[1:])
    d=[row(j)[2]//49%2401 for j in range(9)]
    t=sum(x*y for x,y in zip(g,d))%2401
    print('actual',y,counts,'g2,3,4',g[2]%2401,g[3]%49,g[4]%49,'D23,24',d[3],d[4]%343,'sum',t)
    assert (g[2]%2401,g[3]%49,g[4]%49,d[3],d[4]%343,t)==(294,48,21,1813,245,1225)
    return True

if __name__=='__main__':
    if not __debug__:raise RuntimeError('use assertions')
    for b,c in [(0,0),(1,2),(3,5)]:
        assert any(actual((94,339-49*b,148-49*(b+c)+343*j,1+49*b,44+49*c)) for j in range(1,7))
