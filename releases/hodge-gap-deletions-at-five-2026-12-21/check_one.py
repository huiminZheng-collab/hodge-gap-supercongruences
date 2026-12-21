"""Every core of deletion weight 1. Integer packing with exact positive coefficients."""
from collections import Counter
from math import comb, gcd
from functools import cache

if not __debug__:raise RuntimeError("Enable assertions")
B=2**80
assert 23*10**3*22**4*23**9<B


@cache
def blocks(p,n,m,t):
    # First build the unshifted polynomial D_m, then translate by the binomial formula.
    assert m%p
    a=[1]
    for i in range(1,m):
        if gcd(i,m)!=1:continue
        for j in range(1,(i*pow(m,-1,p)-1)%p+1):
            a=[(x+y*pow(j,-1,p))%p for x,y in zip(a+[0],[0]+a)]
    def factor(b):
        poly=[sum(c*comb(i,j)*pow(b,i-j,p) for i,c in enumerate(a) if i>=j)%p
              for j in range(n)]
        def prod(u,v):
            return [sum(u[t]*v[i-t] for t in range(i+1))%p for i in range(n)]
        out=[1]+[0]*(n-1)
        k=t
        while k:
            if k%2:out=prod(out,poly)
            k//=2
            if k:poly=prod(poly,poly)
        return sum(v*B**i for i,v in enumerate(out))
    return [factor(b) for b in range(p)]


@cache
def phi(m):
    return sum(gcd(i,m)==1 for i in range(m))


def test(m,p,n,x,y,z):
    d=x+2*y+2*z+phi(m)
    n=min(n,(d-1)//2)
    assert 2<=n<=10 and p<=23
    terms=zip(blocks(p,n,2,x),blocks(p,n,3,y),blocks(p,n,4,z),blocks(p,n,m,1))
    cutoff=B**n-1
    r=[(b,a*b1*c*h & cutoff) for b,(a,b1,c,h) in enumerate(terms) if a*b1*c*h & cutoff]
    def col(j):
        q=sum(v*(B+b)**j for b,v in r)
        raw=[(q>>(80*i))%B%p for i in range(n)]
        # Through degree 9 only two positive coefficients of the output unit can occur.
        e=(-d*pow(2,-1,p))%p
        return [(v+sum((-1)**t*comb(e,t)*raw[i-t*(p-1)] for t in range(1,i//(p-1)+1)))%p
                for i,v in enumerate(raw)]
    u,v=col(0),col(1)
    first=2
    if not u[1] and (u[0] or not v[0]):
        a=next((i for i,c in enumerate(u) if c),None)
        if a is None:return 0
        j=next((i for i,c in enumerate(u) if c and (u[a]*v[i]-v[a]*c)%p),None)
        if j is None:return 0
        first=j+1
    # Echelonize each column with the earliest available pivot row.
    pivots={}
    last=-1
    for j in range(n):
        w=col(j) if j>1 else (v if j else u)
        for i,q in pivots.items():
            c=w[i]
            if c:w=[(a-c*b)%p for a,b in zip(w,q)]
        i=next((i for i,c in enumerate(w) if c),None)
        if i is None:return 0
        assert i not in pivots
        inv=pow(w[i],-1,p)
        pivots[i]=[(a*inv)%p for a in w]
        last=max(i,last)
        if last<=j and j+1>=first:return j+1
    return 0


def all_one(m):
    pairs=[(x,s) for x in range(5) for s in range(20) if not test(m,5,5,x,0,20+s-x)]
    small=[]
    for x in range(230):
        for w in range(10):
            if x+2*w+phi(m)<5:continue
            for z in range(w+1):
                if not test(m,5,5,x,w-z,z) and not test(m,11,10,x,w-z,z):
                    small.append((x,w-z,z))
    print("m",m,"pairs",pairs,"small",small,flush=True)
    extra={6:(1,0,1,7),8:(1,0,0,7),12:(1,1,0,7),14:(0,0,0,13)}
    expected=[]
    if m in extra:
        x,y,z,p=extra[m]
        assert test(m,p,2,x,y,z)==2
        expected.append((x,y,z))
    if m==6:
        expected.append((222,0,0))
        assert [x%100 for x in range(102,202,20) if not test(6,5,10,x,0,0)]==[22]
    assert small==expected
    cnt=Counter()
    left=[]
    for x0,s in pairs:
        for x in range(x0,110,5):
            for y in range(110):
                for z in range((s-x-y)%10,120,10):
                    k=test(m,11,10,x,y+110*(z<10),z)
                    cnt[k]+=1
                    if not k:left.append((x,y,z))
    assert sum(cnt.values())==len(pairs)*22*110*12
    print("large",sum(cnt.values()),sorted(cnt.items()),"left",len(left),left[:6],flush=True)
    if m not in (14,24):
        assert not left
        return
    assert len(left)==8 and min(t[2] for t in left)==32
    classes=sorted({(x%22,y%22,z%22) for x,y,z in left})
    print("all q11 lifts",sorted(left),flush=True)
    print("mod22",classes,flush=True)
    assert len(classes)==4
    tally=Counter()
    for u,v,h in classes:
        for x in range(u,506,22):
            for y in range(v,506,22):
                for z in range(h,506,22):
                    k=test(m,23,10,x,y,z+506*(z<10))
                    assert k,(m,x,y,z)
                    tally[k]+=1
    print("q23",sum(tally.values()),sorted(tally.items()),flush=True)
    assert sum(tally.values())==4*23**3


if __name__=='__main__':
    ms=[m for m in range(6,25) if m%5 and sum(gcd(j,m)==1 for j in range(1,(m-1)//5+1))==1]
    assert ms==[6,7,8,9,12,14,18,24]
    for m in ms:all_one(m)
    print("PASS")
