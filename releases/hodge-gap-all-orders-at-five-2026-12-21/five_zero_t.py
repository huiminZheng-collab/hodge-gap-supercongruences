"""All quinary multisets using denominators 2, 6 and 12, with 2..4 deletions."""
if not __debug__:
    raise RuntimeError("Run without Python optimization or use replay.py")

from functools import cache
from math import gcd,prod


@cache
def numerators(m):
    return tuple(i for i in range(1,m) if gcd(i,m)==1)


def tables(W):
    M=5**W
    @cache
    def entry(m,n,b):
        nums=numerators(m)
        h=1
        for j in range(5*n):
            for i in nums:
                if (m*j+i)%5:
                    h=h*(m*j+i)%M
            if (j+1)%5:
                h=h*pow(m*(j+1),-len(nums),M)%M
        for j in range(5*n,5*n+b):
            h=h*prod(m*j+i for i in nums)*pow(m*(j+1),-len(nums),M)%M
        return h
    return entry


def solve(a,j,I,entry):
    W=a*(I+1)
    M=5**W
    @cache
    def terms(n,b):
        z=pow(entry(6,n,b),a-j,M)*pow(entry(12,n,b),j,M)%M
        return z,entry(2,n,b)
    @cache
    def centered(k,i,n,last):
        if i==0:
            return 1
        def image(t):
            s=0
            for b in range(last+1):
                z,x=terms(t,b)
                s+=z*pow(x,k,M)*centered(k,i-1,5*t+b,last)
            return s
        return (image(n)-image(0))%M

    def test(k,i,last):
        return all(centered(k,i,5*n,last)%5**(a*(i+1))==0 for n in (1,2,3,4,5))

    small=[]
    for k in range(max(0,a*I-2*j)):
        if all(test(k,i,4) for i in range(1,I+1)):
            small.append(k)
    hits=[]
    for residue in range(4):
        k=residue
        d=0
        for i in range(1,I+1):
            N=(a-1)*(i+1)
            for e in range(d,N):
                vals=[centered(k+4*z*5**e,i,5,2) for z in range(5)]
                h=5**(i+1+e)
                assert all((v-vals[0]-h*z)%(5*h)==0 for z,v in enumerate(vals))
                valid=[z for z,v in enumerate(vals) if v%(5*h)==0]
                if not valid:
                    break
                assert len(valid)==1
                k+=4*valid[0]*5**e
            else:
                if test(k,i,2):
                    hits.append((i,k))
                    d=N
                    continue
            break
    return small,hits


if __name__=='__main__':
    for a in (2,3,4):
        I=3
        entry=tables(a*(I+1))
        for j in range(a+1):
            out=solve(a,j,I,entry)
            print('a',a,'m12 count',j,'finite, infinite',out,flush=True)
