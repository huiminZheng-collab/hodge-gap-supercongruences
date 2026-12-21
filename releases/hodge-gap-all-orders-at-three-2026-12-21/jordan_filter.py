"""Finite part of the proof for Jordan moments at three. Only stdlib."""

if not __debug__:
    raise RuntimeError("Run without Python optimization or use replay.py")

from math import gcd,prod
from fractions import Fraction
from functools import lru_cache


@lru_cache(None)
def ninth(m):
    ps=list(primes_dividing(m))
    def jordan(r):
        return (m//prod(ps))**r * prod(p**r-1 for p in ps)
    return jordan(9)-85*jordan(3)+84*jordan(1)


def primes_dividing(n):
    p=2
    while p*p<=n:
        if n%p==0:
            yield p
            while n%p==0:
                n//=p
        p+=1
    if n>1:
        yield n


def row(m):
    ps=list(primes_dividing(m))
    def jordan(r):
        return (m//prod(ps))**r * prod(p**r-1 for p in ps)
    a=(2*jordan(1)+(1 if m%3==1 else -1)*prod(2 if p%3==2 else 0 for p in ps))//6
    D=jordan(5)-5*jordan(3)+4*jordan(1)
    E=jordan(7)-21*jordan(3)+20*jordan(1)
    assert D>0 and D%360==0
    return a,m,D//360,E


def candidates(rows,cap):
    best=[0]*(cap+1)
    counts=[1]+[0]*cap
    for a,m,D,E in rows:
        for j in range(a,cap+1):
            best[j]=max(best[j],D+best[j-a])
            counts[j]+=counts[j-a]
    return best,counts


def find(rows,a):
    mod=3**max(a-6,0)
    items=[r for r in rows if r[0]<=a]
    items.sort(key=lambda r:Fraction(r[2],r[0]))
    assert all(u[2]*v[0]<=v[2]*u[0] for u,v in zip(items,items[1:]))
    def rec(limit,room,d,e,seq):
        if not room:
            if d%mod==0:
                yield seq,d,e
            return
        i=limit
        while i>=0:
            b,m,D,E=items[i]
            step=mod-d%mod
            if room*D<b*step:
                return
            if room>=b:
                yield from rec(i,room-b,d+D,e+E,seq+(m,))
            i-=1
    yield from rec(len(items)-1,a,0,0,())


def v3(n):
    i=0
    while n%3==0:
        n//=3
        i+=1
    return i


def main():
    cap=47
    cutoff=16000
    assert cutoff**3 > 8**3*(6*cap)**4
    assert 8**15*(6*48)**20 < 3**(3*(48-4))
    assert 49**20<27*48**20
    rows=[row(m) for m in range(4,cutoff+1) if m%3]
    rows=[r for r in rows if r[0]<=cap]
    assert all(a==sum(gcd(i,m)==1 for i in range(1,m//3+1)) for a,m,_,_ in rows)
    best,counts=candidates(rows,cap)
    assert max(m for _,m,_,_ in rows)==350
    print('number of orbits =',len(rows),'largest denominator =',max(m for _,m,_,_ in rows))
    print('a  multisets  max(D/360)  modulus  #D  #D,E  #D,E,F')
    for a in range(7,cap+1):
        mod=3**(a-6)
        hits=list(find(rows,a)) if best[a]>=mod else []
        sevens=[r for r in hits if r[2]%3**(a-5)==0]
        nines=[r for r in sevens if sum(ninth(m) for m in r[0])%3**(a-6)==0]
        print(a,counts[a],best[a],mod,len(hits),len(sevens),len(nines))
        if a>=18:
            assert not hits
        if a>=12:
            assert not sevens


if __name__=='__main__':
    main()
