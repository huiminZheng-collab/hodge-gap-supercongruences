"""Quinary simultaneous elimination of three free denominators.
Integer-only finite search. The only noninteger coefficients use Fraction.
"""
if not __debug__:
    raise RuntimeError("Run without Python optimization or use replay.py")

from math import comb,gcd,prod,factorial
from fractions import Fraction as F
from functools import cache
from collections import defaultdict,Counter
from pathlib import Path
from bisect import bisect_right


def vp(n):
    assert n
    t=0
    while n%5==0:
        t+=1
        n//=5
    return t


def series_check():
    d=defaultdict(F)
    for j in range(1,6):
        S=[F(0)]*(2*j+2)
        for i in range(2*j,-1,-1):
            a=comb(j,i-j) if i>=j else 0
            S[i+1]=(F(a)-sum(S[u]*comb(u,i) for u in range(i+2,len(S))))/(i+1)
        h=F((-1)**(j-1)*25**j,j)*(F(1,4**j)+F(1,6**j))
        for i,t in enumerate(S):
            d[i]+=t*h
    out=tuple(vp(d[i].numerator)-vp(d[i].denominator) for i in (3,5,7,9))
    assert out==(3,3,7,8)
    print('H3,H5,H7,H9 valuations',out)


N=8000
CAP=51
SCALE=5*factorial(9)
K=47
MOD=5**K


@cache
def orbit(m):
    """Return C, L3, L5, L7, L9 and phi by proper-divisor subtraction."""
    # log(m^4)/5 = ((m^4)^(5^K)-1)/5^(K+1) mod 5^K.
    log=((pow(m,4*5**K,5**(2*K+1))-1)//5**(K+1))%MOD
    z=[m*log]+[m**j-m for j in (3,5,7,9)]+[m]
    for d in range(1,m):
        if m%d==0:
            z=[x-y for x,y in zip(z,orbit(d))]
    z[0]%=MOD
    return tuple(z)


def vector(m):
    c,l,u,v,w,phi=orbit(m)
    assert (u-5*c)%25==0 and (v-l)%5==0
    return (c,l,(u-5*c)//25,(v-l)//5)


def determinant(cols):
    if not cols:
        return 1
    return sum((-1)**j*col[0]*determinant([c[1:] for i,c in enumerate(cols) if i!=j])
               for j,col in enumerate(cols))


FREE=[vector(m) for m in (2,3,4)]
BASEDET=determinant([v[:3] for v in FREE])
assert BASEDET%5!=0


def catalog():
    assert 2*(16*52)**12 < (SCALE//25)*5**(52-8)
    assert 53**12<5*52**12
    assert N**3>(16*CAP)**4
    items=[]
    for m in range(6,N+1):
        if m%5==0:
            continue
        a=sum(1 for x in range(5,m,5) if gcd(m,x)==1)
        if m<4096:
            assert sum(gcd(m,x)==1 for x in range(1,m))<=8*a
        if a>CAP:
            continue
        c,l,u,v,w,phi=orbit(m)
        D=w-30*v+273*u-820*l
        assert 0<D<2*m**9 and D%SCALE==0
        assert phi<=8*a
        E=determinant(FREE+[vector(m)])%(5**(K-1))
        items.append((a,m,D//SCALE,E))
    return sorted(items)


def maxima(items):
    top=[[0]*(CAP+1)]
    count=[1]+[0]*CAP
    for a,m,D,E in items:
        r=top[-1].copy()
        for j in range(a,CAP+1):
            r[j]=max(r[j],r[j-a]+D)
            count[j]+=count[j-a]
        top.append(r)
    assert all(top[-1][a]<5**(a-10) for a in range(37,CAP+1))
    return top,count


def small(items,cutoff=6):
    out=[[] for _ in range(cutoff+1)]
    def rec(start,c,d,e,row):
        out[c].append((d,e,start if row else -1,row))
        for j in range(start,len(items)):
            a,m,D,E=items[j]
            if c+a>cutoff:
                break
            rec(j,c+a,d+D,e+E,row+(m,))
    rec(0,0,0,0,())
    return out


def scan(A,items,top,tails,save=False):
    dm=5**max(0,A-10)
    em=5**max(0,A-8)
    count=[0,0]
    hit=[]
    by_d=[]
    both=[]
    for lst in tails:
        dct=defaultdict(list)
        pairs=defaultdict(list)
        for d,e,x,r in lst:
            dct[d%dm].append(x)
            pairs[d%dm,e%em].append((x,r))
        for ar in dct.values():
            ar.sort()
        for ar in pairs.values():
            ar.sort()
        by_d.append(dct)
        both.append(pairs)
    def rec(index,room,d,e,seq):
        if room<len(tails):
            want=(-d)%dm
            count[0]+=bisect_right(by_d[room].get(want,()),index)
            for x,r in both[room].get((want,(-e)%em),()):
                if x>index:
                    break
                count[1]+=1
                if save:
                    hit.append(tuple(sorted(seq+r)))
            return
        step=dm-d%dm
        while index>=0 and top[index+1][room]>=step:
            a,m,D,E=items[index]
            if a<=room:
                rec(index,room-a,d+D,e+E,seq+(m,))
            index-=1
    rec(len(items)-1,A,0,0,())
    if save:
        assert len(hit)==len(set(hit))
        return count,hit
    return count,[]


if __name__=='__main__':
    series_check()
    items=catalog()
    top,count=maxima(items)
    tails=small(items)
    print('free determinant mod 5',BASEDET%5)
    print('types',len(items),'largest denominator',max(m for _,m,_,_ in items))
    print('highest cost allowed by maxima',max(a for a in range(11,52) if top[-1][a]>=5**(a-10)))
    print('a all D DE')
    lines=[]
    for a in range(3,37):
        counts,hits=scan(a,items,top,tails,a>=13)
        print(a,count[a],*counts,flush=True)
        for row in sorted(hits):
            lines.append(' '.join(map(str,(a,*row))))
    Path(__file__).with_name('five_rows.txt').write_text('\n'.join(lines)+'\n',encoding='ascii')
