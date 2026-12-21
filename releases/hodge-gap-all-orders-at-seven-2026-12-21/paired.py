"""Independent finite checks of the moment lift in two-columns.md, section 3."""
from math import isqrt
def mul(a,b,p):
    z=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):z[i+j]=(z[i+j]+x*y)%p
    return z
def check(p):
    m=(p-1)//2
    # Symmetric pair counts and actual first-order changes of paired parameters.
    M=[[ (pow(x,-j,p)+pow(1-x,-j,p)-2)%p for x in range(2,m+2)]+
       [j*(pow(1-x,-1-j,p)-pow(x,-1-j,p))%p for x in range(2,m+1)] for j in range(1,p-1)]
    for j in range(len(M)):
        i=next(i for i in range(j,len(M)) if M[i][j])
        M[i],M[j]=M[j],M[i]
        inv=pow(M[j][j],-1,p)
        for i in range(j+1,len(M)):
            M[i]=[(x-inv*M[i][j]*y)%p for x,y in zip(M[i],M[j])]
    D=[1]
    for x in range(2,p):
        D=mul(D,[1,pow(x*(1-x),-1,p)],p)
    y=[1]
    for j in range(1,p-1):
        y.append((-2*(2*j-1)*pow(j,-1,p)*y[-1])%p)
    assert mul(D,y,p)[p-2]==p-1
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    P=[p for p in range(5,128,2) if all(p%k for k in range(3,isqrt(p)+1,2))]
    for p in P:check(p)
    print('Pair matrix nonsingular and polynomial coefficient -1 at',len(P),'primes',P)
