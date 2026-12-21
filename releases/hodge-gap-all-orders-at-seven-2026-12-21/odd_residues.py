"""Check the harmonic and inverse-power tests independently by finite field elimination."""
from math import isqrt

def det(M,p):
    M=[row[:] for row in M]
    s=1
    for i in range(len(M)):
        k=next((k for k in range(i,len(M)) if M[k][i]%p),None)
        if k is None:return 0
        if i!=k:
            M[i],M[k]=M[k],M[i]
            s=-s
        s=s*M[i][i]%p
        for j in range(i+1,len(M)):
            c=M[j][i]*pow(M[i][i],-1,p)%p
            M[j]=[(x-c*y)%p for x,y in zip(M[j],M[i])]
    return s

def check(p):
    m=(p-1)//2
    ps=[sorted({x,p+1-x}) for x in range(2,m+2)]
    squares={j*j%p for j in range(1,p)}
    W=[0 if x*(x-1)%p in squares else 2 for x in range(2,m+2)]
    def H(j):
        h=[0]
        for i in range(1,p):h.append((h[-1]+pow(i,-j,p))%p)
        return [sum(h[x-1] for x in pair)%p for pair in ps]
    def E(j):
        return [sum(pow(x,-j,p)-1 for x in pair)%p for pair in ps]
    def dot(r):return sum(x*y for x,y in zip(W,r))%p
    A=[H(2*i+1) for i in range(m)]
    B=[E(i+1) for i in range(m)]
    assert det(A,p) and det(B,p)
    assert [dot(r) for r in B]==[0]*(m-1)+[(-1)**m%p]
    assert bool(det([H(1)]+B[:-1],p))==bool(dot(H(1)))
    if p==7:
        assert [H(1),E(1),E(2)]==[[2,3,3],[1,6,1],[1,4,3]]
        print('p=7 determinant',det([H(1),E(1),E(2)],p),'H1(W)',dot(H(1)))
    if not dot(H(1)):
        print('H1 zero at',p,'H3',dot(H(3)),'counts',W)
    if p==59:assert dot(H(1))==0 and dot(H(3))==14 and W[0]==2

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    primes=[p for p in range(3,201,2) if all(p%d for d in range(2,isqrt(p)+1))]
    for p in primes:check(p)
    print(len(primes),'odd primes through 200')
