"""Cofactor precision at two deletions for t=0."""
if not __debug__:
    raise RuntimeError("Run without Python optimization or use replay.py")

from functools import cache
from five_zero_t import tables


def solve(j,S,entry):
    M=5**(4*S-3)
    @cache
    def terms(n,b):
        z=pow(entry(6,n,b),2-j,M)*pow(entry(12,n,b),j,M)%M
        return z,entry(2,n,b)
    @cache
    def H(k,i,n,last):
        if i==0:
            return 1
        s=0
        for b in range(last+1):
            z,x=terms(n,b)
            s+=z*pow(x,k,M)*H(k,i-1,5*n+b,last)
        return s%M
    @cache
    def delta(k,i,n,last):
        def norm(i):
            return H(k,i,n,last)*pow(H(k,i,0,last),-1,M)%M
        return (norm(i)-norm(i-1))%M
    def test(k,i,last):
        return all(delta(k,i,n,last)%5**(4*i-3)==0 for n in (1,2,3,4,5))

    small=[]
    for k in range(max(0,4*S-5-2*j)):
        if all(test(k,i,4) for i in range(2,S+1)):
            small.append(k)
    hits=[]
    for residue in range(4):
        k=residue
        d=0
        for i in range(2,S+1):
            N=3*(i-1)
            for e in range(d,N):
                vals=[delta(k+4*z*5**e,i,1,2) for z in range(5)]
                h=5**(i+e)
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
    I=4
    entry=tables(4*I-3)
    for j in range(3):
        print('m12 count',j,'finite, infinite',solve(j,I,entry),flush=True)
