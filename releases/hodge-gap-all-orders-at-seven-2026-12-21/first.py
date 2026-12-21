if not __debug__:
    raise RuntimeError("Enable assertions, or use replay.py")

from math import gcd,prod,comb
from itertools import product,combinations_with_replacement
from collections import Counter
from functools import cache

@cache
def orb(m,M=7**10):
    return [a*pow(m,-1,M)%M for a in range(1,m) if gcd(a,m)==1]

def nus(m):
    return [x for x in orb(m) if x%7==0]

def ret(m):
    return [x for x in orb(m) if x%7 not in (0,1)]

def cnt(ms):
    z = [x%7 for m in ms for x in ret(m)]
    return tuple(z.count(i) for i in (2,3,4))

def types(a):
    return [m for m in range(8,344) if m%7 and len(nus(m))==a]

TYPES = list(combinations_with_replacement(types(1),2)) + [(m,) for m in types(2)]

def p1(m):
    M=343
    a = prod((x+j)%M for x in orb(m) for j in range(7) if (x+j)%7)
    r = a*pow(720,-len(orb(m)),M)%M
    h = (r-1)//7
    return (h-7*h*h*25)%49

@cache
def rows(m):
    R = ret(m)
    h = (p1(m)-sum(nus(m)))%49
    E = tuple(sum(pow(x,-i,49)-1 for x in R)%49 for i in range(1,7))
    A = prod(R)%49
    g = ((pow(A,6,49)-1)//7)%7
    return (h,)+E+(g,)

def adjust(ms,T,U,K,d,e,period=49):
    t,u,k = cnt(ms)
    x = (K-k)%period
    y = (U-u-d)%period
    z = (T-t-d-e)%period
    z += period*((3-(z+d+e+t)-2*(x+k))%6)
    return (x,y,z,d,e)

def linear(ms):
    base = adjust(ms,0,0,0,0,0)
    def add(v):
        return tuple((sum(rows(m)[j] for m in ms)+sum(rows(m)[j]*x for m,x in enumerate(v,2)))%49 for j in range(8))
    y = add(base)
    assert all(v%7==0 for v in y[:7])
    y = [x//7 for x in y[:7]]+[y[7]%7]
    return y

@cache
def columns():
    return [[r[j] for r in [[x%7 for x in rows(m)] for m in (4,3,2)]+[
        [((v-u-w)%49)//7 for v,u,w in zip(rows(5),rows(4),rows(3))],
        [((v-u)%49)//7 for v,u in zip(rows(6),rows(4))]]] for j in range(7)]

def solve(A,n):
    C=[row[:] for row in A]
    piv=[]
    for j in range(n):
        k=len(piv)
        for l in range(k,len(C)):
            if C[l][j]%7:
                break
        else: continue
        C[k],C[l]=C[l],C[k]
        v=pow(C[k][j],-1,7)
        C[k]=[x*v%7 for x in C[k]]
        for i,row in enumerate(C):
            if i!=k:C[i]=[(x-row[j]*y)%7 for x,y in zip(row,C[k])]
        piv.append(j)
    if any(r[-1]%7 for r in C[len(piv):]):return []
    free=[j for j in range(n) if j not in piv]
    ans=[]
    for D in product(range(7),repeat=len(free)):
        v=[0]*n
        for j,x in zip(free,D):v[j]=x
        for j,r in zip(piv,C):
            v[j]=(r[-1]-sum(x*y for x,y in zip(v,r)))%7
        ans.append(tuple(v))
    return ans

def first(ms):
    y=linear(ms)
    C=columns()
    for T,U,K,d,e in solve([r+[-c] for r,c in zip(C[:5],y)],5):
        t,u,k = cnt(ms)
        vals=adjust(ms,7*T,7*U,7*K,d,e)
        r=[(sum(rows(m)[j] for m in ms)+sum(rows(m)[j]*x for m,x in enumerate(vals,2)))%49 for j in range(8)]
        assert not any(r[:5])
        g=r[-1]%7
        if g in (0,5):
            yield (T,U,K,d,e,g,r[5]//7,r[6]//7)

if __name__=='__main__':
    print('types',len(TYPES))
    print('columns',columns())
    print('nullity',len(solve([r+[0] for r in columns()[:5]],5)))
    C=Counter()
    for ms in TYPES:
        out=list(first(ms))
        if out:print(ms,len(out),out[:3])
        for y in out:C[y[5:]]+=1
    print(C)
