"""The secondary singular block at three quinary deletions."""
if not __debug__:
    raise RuntimeError("Run without Python optimization or use replay.py")

from fractions import Fraction as F
from math import comb
from collections import Counter
from singular_five import *
import quinary_lift as ql


def h(n,M):
    coeff=F(0)
    for j in range(1,5):
        S=[F(0)]*(2*j+2)
        for i in range(2*j,-1,-1):
            a=comb(j,i-j) if i>=j else 0
            S[i+1]=(F(a)-sum(S[u]*comb(u,i) for u in range(i+2,len(S))))/(i+1)
        if len(S)>n:
            coeff+=S[n]*F((-1)**(j-1)*25**j,j)*(F(1,4**j)+F(1,6**j))
    z=coeff/125
    return z.numerator*pow(z.denominator,-1,M)%M


def term(row,x,M):
    v=(1,)+(0,)*6
    for m in row:
        v=ql.e.multiply(v,ql.factor(m,7,1),M)
    for m,c in zip((2,3,4),x):
        v=ql.e.multiply(v,ql.free_factor(c,m,7,1),M)
    return v


def check():
    items=q.catalog()
    rows=q.scan(3,items,q.maxima(items)[0],q.small(items),True)[1]
    candidates=[]
    count=Counter()
    for row in rows:
        if polynomial(row,3)[2]%25:continue
        count['rows']+=1
        k,t=combine(row)[:2]
        for T,K in ((4,8),(9,3),(14,18),(19,13)):
            for x in range((K-k)%20,100,20):
                for total in range((T-t)%20,100,20):
                    for u in range(25):
                        v=(total-u)%100
                        z=(x,u,v)
                        _,_,_,C,L3,*_=combine(row,z)
                        if C%25:continue
                        count['linear']+=1
                        V=term(row,z,125)
                        if V[2] or V[4] or V[6]:continue
                        count['even']+=1
                        L5=sum(q.orbit(m)[2] for m in row)+sum(q.orbit(m)[2]*d for m,d in zip((2,3,4),z))
                        if (h(5,125)*L5+V[5])%125:continue
                        count['fifth']+=1
                        if (h(3,25)*L3+V[3])%25: continue
                        count['third']+=1
                        candidates.append((row,z))
    print(dict(count),candidates[:10])
    assert not candidates
    return candidates


if __name__=='__main__':
    check()
