"""Adversarial review of the middle rows. No imports of the manuscript programs."""
if not __debug__:
    raise RuntimeError("Enable assertions, or use replay.py")

from math import gcd, comb, prod, factorial
from fractions import Fraction
from itertools import product, combinations
from functools import cache
from collections import Counter, defaultdict


def det(mat):
    return (sum((-1)**i*r[0]*det([s[1:] for s in mat[:i]+mat[i+1:]])
                for i,r in enumerate(mat) if r[0]) if mat else 1)


# A radix large enough to multiply the three reduced coefficient arrays without
# carries. A subsequent step reduces every coefficient modulo seven.
BASE = 1<<32
DEG = 720
def pack(v):
    return sum(y*BASE**j for j,y in enumerate(v))


@cache
def block(r,n):
    ys=[r,8-r] if r!=4 else [4]
    z=[1]
    for _ in range(n):
        for y in ys:
            for i in range(1,y):
                u=pow(i,-1,7)
                z=[(v+u*w)%7 for v,w in zip(z+[0],[0]+z)]
    return pack(z)


@cache
def h(i,l):
    return -comb(l,i)%7 if l>=i+6 and (l-i)%6==0 else 0


@cache
def h_weights(i,j):
    return [(n,h(i,n+j)) for n in range(DEG+1) if h(i,n+j)]


@cache
def seed_weights(a,i):
    ls=[]
    for n in range(DEG+1):
        c=sum((-1)**l*comb(a,l)*h(i,n+6*l) for l in range(a+1))%7
        if c:
            ls.append((n,c))
    return ls


def screen():
    ans=defaultdict(list)
    for t,u in product(range(49),repeat=2):
        if t and not t%7 and not u%7:
            continue
        Z=block(2,t)*block(3,u)
        for k in range((-3*t-u)%7,49,7):
            assert (2*t+3*u+3*k)%7==0
            n=2*t+2*u+k
            raw=Z*block(4,k)
            b=raw.to_bytes(4*(DEG+1),'little')
            D=[int.from_bytes(b[j:j+4],'little')%7 for j in range(0,len(b),4)]
            assert D[0]==1 and not D[1]
            sub={}
            minors={}
            for a in (3,4,5):
                if not t and u<a:
                    continue
                if any(D[1:a]):
                    continue
                values={}
                def row(i):
                    return sum(D[j]*y for j,y in seed_weights(a,i))%7
                for i in range(a,a+6):
                    if i<=6 or (a>=4 and i==8):
                        values[i]=(row(i)+(4*(2*a+n)*row(i-6) if i>=6 else 0))%7
                for j in range(6):
                    if not any(values.get(i,0) for i in range(a,a+j+1)):
                        continue
                    if j not in minors:
                        for i,l in product(range(j+1),repeat=2):
                            if (i,l) not in sub:
                                sub[i,l]=sum(D[v]*x for v,x in h_weights(i,l))%7
                        minors[j]=det([[sub[i,l] for l in range(j+1)] for i in range(j+1)])%7
                    if minors[j]:
                        break
                else:
                    ans[a].append((t,u,k))
    assert ans=={3:[(1,0,4),(1,0,46)]}
    print('Hasse trace screen',dict(ans),flush=True)


@cache
def orbit(m):
    return tuple(i for i in range(1,m) if gcd(m,i)==1)


def price(m):
    return sum(i%7==0 for i in orbit(m))


def rows(cost):
    # The independent seven-catalog estimate m <= (28*price)^(4/3)
    # gives m < 730 for price <= 5.
    assert 730**3>(28*5)**4
    types=[(price(m),m) for m in range(8,730) if m%7 and price(m)<=cost]
    def rec(a,lo,seq):
        if not a:
            yield seq
        for j in range(lo,len(types)):
            b,m=types[j]
            if b<=a:
                yield from rec(a-b,j,seq+(m,))
    return rec(cost,0,())


def pi(row):
    z=[1]
    for m in row:
        for i in orbit(m):
            if i%7==0:
                y=i//7*pow(m,-1,2401)%2401
                z=[(u+v*y)%2401 for u,v in zip([0]+z,z+[0])]
    return z


@cache
def datum(m):
    phi=len(orbit(m))
    c=0
    j3=1
    b=m
    for p in range(2,m+1):
        if b%p:
            continue
        r=0
        while b%p==0:
            r+=1
            b//=p
        f=sum(Fraction((-1)**(k+1)*(p**6-1)**k,7*k) for k in range(1,9))
        c+=(phi*r+phi//(p-1))*f.numerator*pow(f.denominator,-1,343)
        j3*=(p**3-1)*p**(3*(r-1))
    xs=[i*pow(m,-1,343)%343 for i in orbit(m)]
    vs=[x for x in xs if x%7>1]
    for x in xs:
        if not x%7:
            vs.extend((1+x,1-x))
    E=tuple(sum(pow(y,-j,343)-1 for y in vs)%343 for j in range(1,6))
    return E+(c%343,(j3-phi)%343)


def lift():
    free=[datum(m) for m in range(2,7)]
    def effect(x):
        return tuple(sum(t*v for t,v in zip(x,y)) for y in zip(*free))
    pre=defaultdict(list)
    for x in product(range(7),repeat=5):
        pre[tuple(v%7 for v in effect(x)[:5])].append(x)
    assert len(pre)==343
    for a in (3,4,5):
        counts=Counter()
        for row in rows(a):
            counts['all']+=1
            z=pi(row)
            if any(i%7 for i in z[2:a:2]):
                continue
            counts['even']+=1
            if any((z[i]+(-7*a+49*z[a-1])*z[i-1]+49*comb(a+1,2)*z[i-2])
                   %7**min(3,a-i+1) for i in range(2,a,2)):
                continue
            counts['poly']+=1
            rhs=tuple(map(sum,zip(*(datum(m) for m in row))))
            xs=[(0,)*5]
            for power in (1,7,49):
                ls=[]
                for x in xs:
                    r=tuple(-(v+y)//power%7 for v,y in zip(rhs[:5],effect(x)))
                    ls.extend(tuple(q+power*t for q,t in zip(x,y)) for y in pre[r])
                xs=ls
            assert len(xs)==49
            cls=set()
            tests=set()
            for x in xs:
                y=[(q+r)%343 for q,r in zip(rhs,effect(x))]
                assert not any(y[:5])
                cls.add((x[0],(x[1]+x[3])%343,(x[2]+x[3]+x[4])%343,x[3]%49,x[4]%49))
                tests.add(tuple(y[-2:]))
            assert len(cls)==len(tests)==1
            c,l3=tests.pop()
            if (c+7**(a-1)*z[1])%343:continue
            counts['linear']+=1
            if a>3 and (2*l3-7**(a-3)*z[3])%7**(a-2):continue
            counts['cubic']+=1
            assert row==(18,20,20) and c==147 and l3==294
            assert cls=={(94,340,193,1,44)}
            print('untransformed lifts',len(xs),row,c,l3,cls,'Pi',z,flush=True)
        print('screen',a,counts,flush=True)
        assert tuple(counts[k] for k in ('all','even','poly','linear','cubic'))=={
            3:(430,68,9,1,1),4:(2010,324,6,1,0),5:(8323,46,0,0,0)}[a]


if __name__=='__main__':
    lift()
    screen()
