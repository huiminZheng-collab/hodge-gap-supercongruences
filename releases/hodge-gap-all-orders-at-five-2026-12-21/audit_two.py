"""Independent check of the two-deletion primary branch, using all five digits."""
if not __debug__:
    raise RuntimeError("Run without Python optimization or use replay.py")

from audit_one_five import M,orbit,orbit_power,mul,shifted,newton
from itertools import product,combinations_with_replacement
from functools import lru_cache
from math import gcd

@lru_cache(None)
def base(ms):
    W=[(1,)+(0,)*8]*5
    for m in ms:
        W=[mul(x,y) for x,y in zip(W,orbit_power(m,1))]
    return W

def check(ms,x,u,v,second):
    W=base(ms)
    for m,h in [(2,x),(3,u),(4,v)]:
        W=[mul(z,y) for z,y in zip(W,orbit_power(m,h))]
    if not second and sum(w[1] for w in W)%25:return 0
    U=[[0]*9 for i in range(9)]
    for b,w in enumerate(W):
        if not any(w):continue
        for j,s in enumerate(shifted(b,8)):
            for i in range(9):
                U[i][j]+=sum(w[i-r]*s[r] for r in range(min(i,j)+1))
    lam=[1]+[0]*8
    for _ in range(5):
        lam=[sum(x*5**i*y for i,(x,y) in enumerate(zip(lam,r)))%M for r in zip(*U)]
        lam=[(z*pow(lam[0],-1,M))%M for z in lam]
    D=[[(x-row[0]*y)%M for x,y in zip(row,lam)] for row in U]
    L=newton(D)
    if not second:
        return 1 if L[3]%25 or L[4]%25 else 2 if L[5]%25 else 3
    if L[4]%125:return 0
    if L[5]%125:return 1
    # Unscaled X-coefficients of the difference of the two normalized iterates.
    A=[r[0]%M for r in U]
    B=[sum(5**i*x*y for i,(x,y) in enumerate(zip(A,r)))%M for r in U]
    return 2 if any((A[i]*B[0]-B[i]*A[0])%5**(5-i) for i in range(1,5)) else 3

def run():
    cost={m:sum(1 for j in range(5,m,5) if gcd(m,j)==1) for m in range(6,126) if m%5}
    rows=[(m,) for m,c in cost.items() if c==2]+list(combinations_with_replacement(
        [m for m,c in cost.items() if c==1],2))
    assert len(rows)==41
    C=[0]*4
    L=[0]*4
    for ms in rows:
        residues=[i%5 for m in ms for i in orbit(m)]
        k0,t0=residues.count(3),residues.count(4)
        for K,T,u in product(range(0,25,5),range(0,25,5),range(5)):
            x=(K-k0)%25
            v=(T-t0-u)%25
            v+=25*((2-k0-t0-x-u-v)%4)
            j=check(ms,x,u,v+100,False)
            C[j]+=1
            if j!=3:continue
            assert not K and not T
            for i,j,b in product(range(5),repeat=3):
                L[check(ms,x+25*i,u+5*b,v+500+75*i-5*b+100*j,True)]+=1
    print('first failure by stage, then survivors',C,L)
    assert C==[4100,984,34,7] and L==[700,140,35,0]
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    run()
