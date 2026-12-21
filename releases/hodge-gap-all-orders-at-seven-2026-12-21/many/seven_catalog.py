"""Orbit moments and the complete positive-cost catalog at seven."""
if not __debug__:
    raise RuntimeError("Enable assertions, or use replay.py")

from collections import Counter
from functools import cache
from math import prod, gcd, factorial
from pathlib import Path

ROOT = Path(__file__).resolve().parent
P = 7
CAP = 69
LIMIT = 25000
E_POWER = 10
PREC = 52
M = P**PREC


@cache
def divs(m):
    ls = [(m,1)]
    d = 2
    while d*d <= m:
        if m%d == 0:
            ls.extend([(u//d,-s) for u,s in ls])
            while m%d == 0:
                m //= d
        d += 1
    if m>1:
        ls.extend([(u//m,-s) for u,s in ls])
    return tuple(ls)


def price(m):
    return sum(s*(d//P) for d,s in divs(m))


def jordan(m,k):
    return sum(s*d**k for d,s in divs(m))


@cache
def log7(d):
    return (pow(d,6*M,P*M*M)-1)//(P*M)


@cache
def moment(m):
    c = sum(s*d*log7(d) for d,s in divs(m))%M
    l3,l5,l7,l9,l11,l13 = (jordan(m,j)-jordan(m,1) for j in range(3,14,2))
    assert (l7-P*c)%49 == (l9-l3)%P == (l11-l5)%P == 0
    return (c,l3,l5,(l7-P*c)//49,(l9-l3)//P,(l11-l5)//P)


def distance(m):
    w = sum(s*prod(range(d-6,d+7)) for d,s in divs(m))
    assert 0<w<2*m**13 and w%(P*factorial(13))==0
    return w//(P*factorial(13))


FREE = tuple(moment(m) for m in range(2,7))


def solve(v):
    """Solve B x = -v in the first five rows and return the last residual."""
    a = [list(z) for z in zip(*FREE,v)]
    det = 1
    mod = M//7
    for i in range(5):
        k = next(j for j in range(i,5) if a[j][i]%7)
        a[i],a[k] = a[k],a[i]
        det = det*a[i][i]*(-1 if k!=i else 1)%7
        s = pow(a[i][i],-1,mod)
        a[i] = [(s*x)%mod for x in a[i]]
        for j in range(6):
            if i==j:
                continue
            h = a[j][i]
            a[j] = [(x-h*y)%mod for x,y in zip(a[j],a[i])]
    assert det==3
    return tuple(-a[i][-1]%mod for i in range(5)),a[5][-1]%mod


@cache
def local(m):
    xs = tuple(x for x in range(1,m) if gcd(x,m)==1)
    inv = pow(m,-1,7)
    counts = Counter(x*inv%7 for x in xs)
    assert counts[0]==price(m)==counts[1]
    assert counts[2]==counts[6] and counts[3]==counts[5]
    roots = sum(1<<(8*(x//7*inv%7)) for x in xs if x%7==0)
    return xs,counts,roots


def catalog():
    assert [sum(pow(x,1-j,49) for x in range(1,7))%49 for j in range(3,14,2)]==[14,14,20,7,35,34]
    assert (28*CAP)**4 < LIMIT**3
    assert 8*(28*70)**52 < (7*factorial(13)*7**56)**3
    assert 71**52<7**3*70**52
    terms=[]
    for m in range(8,LIMIT+1):
        if not m%P:
            continue
        a=price(m)
        assert 1<=a and jordan(m,1)<=14*a
        if a>CAP:
            continue
        xs,n,bits=local(m)
        d=distance(m)
        e=solve(moment(m))[1]%(7**E_POWER)
        terms.append((a,m,d,e,n[6],bits))
    terms.sort()
    return terms


def main():
    terms=catalog()
    print('positive orbit types',len(terms),'max denominator',max(x[1] for x in terms))
    zero=[z[1] for z in terms if z[4]==0]
    assert zero==[8,10,12]
    print('nonfree n6=0',zero)
    print('B determinant mod 7',3)
    print('free rows mod 7',[[x%7 for x in col] for col in FREE])
    maxes=[0]
    for j in range(1,CAP+1):
        maxes.append(max(maxes[j-a]+d for a,m,d,e,t,bits in terms if a<=j))
    high=max(j for j in range(14,CAP+1) if maxes[j]>=7**(j-14))
    print('largest possible cost',high,'max D',maxes[high])
    assert high==49 and maxes[-1]<2**110
    for j in (high,high+1):
        print(j,maxes[j],7**(j-14))
    rows=[z for z in terms if z[0]<=high]
    (ROOT/'catalog.txt').write_text(''.join(' '.join(map(str,r))+'\n' for r in rows),'ascii')


if __name__=='__main__':
    main()
