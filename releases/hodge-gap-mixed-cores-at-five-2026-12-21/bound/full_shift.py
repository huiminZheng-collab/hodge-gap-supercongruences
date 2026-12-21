"""Independent tests for the mixed-core range and full-shift calculation."""
from collections import Counter
from functools import cache
from itertools import combinations
from math import gcd, comb
if not __debug__: raise ValueError("enable assertions")


def count_m(m):
    inv=pow(m,-1,5)
    f=[0]*5
    for i in range(5,m,5):
        if gcd(i,m)==1:f[i//5*inv%5]+=1
    return tuple(f)


def support(f):
    p=[1]
    for i,k in enumerate(f):
        for _ in range(k):
            p=[(i*a+b)%5 for a,b in zip(p+[0],[0]+p)]
    js=[j for j in range(2,len(p)-1) if p[j]]
    if 2 in js or len(set(j%2 for j in js))>1:
        return -1,p
    return max(js,default=0),p

zero=(0,)*5
all_D={m:count_m(m) for m in range(6,3600) if m%5}
D={m:w for m,w in all_D.items() if sum(w)<=35}
assert len(D)==255 and max(D)==588
assert [m for m in D if all((i*pow(m,-1,5)%5!=4 or gcd(i,m)!=1) for i in range(1,m))]==[6,12]


def many(f):
    # Product coefficient. Treat every high denominator independently.
    t={zero:1}
    singles=0
    for w in D.values():
        if any(a>b for a,b in zip(w,f)):continue
        singles+=int(sum(f)%sum(w)==0 and all(a*sum(f)==b*sum(w) for a,b in zip(w,f)))
        for u,c in list(t.items()):
            x=u
            while True:
                x=tuple(a+b for a,b in zip(x,w))
                if any(a>b for a,b in zip(x,f)):break
                t[x]=t.get(x,0)+c
    return t.get(f,0),t.get(f,0)-singles


def census():
    # Skip the large short-support search using the same derivative identity.
    for a in range(6,36):
        by_h=Counter()
        f0=a if a<16 else a//5
        for bars in combinations(range(f0+4),4):
            f=tuple(r-l-1 for l,r in zip((-1,)+bars,bars+(f0+4,)))
            if a>=16:f=tuple(5*x+(a%5 if not i else 0) for i,x in enumerate(f))
            h,p=support(f)
            if h<0 or (a>=16 and h>8):continue
            all_c,mixed=many(f)
            n=mixed if a<16 else all_c
            if n:by_h[h]+=n
        print('census',a,sorted(by_h.items()),sum(by_h.values()),flush=True)


def mul(a,b,n):
    c=[0]*n
    for i,x in enumerate(a[:n]):
        if x:
            for j,y in enumerate(b[:n-i]):
                c[i+j]=(c[i+j]+x*y)%5
    return c


def shift_D(a,x,w,b,n):
    # Compute directly from the individual least representatives.
    c=[1]
    for r,d in enumerate((a,w,x,w,a)):
        for i in range(1,r+1):
            u=pow(i,-1,5)
            f=[(1+b*u)%5,u]
            j=d
            while j:
                if j%2:c=mul(c,f,n)
                j//=2
                f=mul(f,f,n)
    return c+[0]*(n-len(c))


def direct(a,x,w,n):
    mat=[[0]*n for i in range(n)]
    for b in range(5):
        col=shift_D(a,x,w,b,n)
        for j in range(n):
            for i,val in enumerate(col):
                mat[i][j]=(mat[i][j]+val)%5
            col=[(b*z+y)%5 for z,y in zip(col,[0]+col)]
    # Output multiplier has constant one, skipped for determinant.
    return mat


def determinant(m):
    t=1
    for j in range(len(m)):
        i=next((i for i in range(j,len(m)) if m[i][j]),None)
        if i is None:return 0
        if i!=j:
            m[i],m[j]=m[j],m[i]
            t=-t
        t=t*m[j][j]%5
        inv=pow(m[j][j],-1,5)
        for i in range(j+1,len(m)):
            if m[i][j]:
                k=m[i][j]*inv%5
                m[i]=[(z-k*y)%5 for z,y in zip(m[i],m[j])]
    return t%5


def shifted():
    checks=0
    for x in range(81):
        for w in range(1,81):
            if not(x%5 or w%5): continue
            beta=pow(3,x+w,5)
            if beta!=4:
                k=1
                pred=1+beta
            elif w==1:
                k=4 if x%5==1 else 2
                pred=1 if k==4 else 1-x
            elif w==2:
                k=3 if not x%5 else 2
                pred=-2 if k==3 else -x
            else:
                k=2 if x%5 else 3
                pred=-x if k==2 else -2*w
            if beta!=4:
                assert 2<5*(x+2*w)  # size a+1, not a+q
            elif not 2*k<x+2*w:
                assert (x,w) in ((1,1),(0,2))
                for q in (1,5,25):
                    a=6
                    G=a+(q*(2*w+x)-1)//2
                    mat=direct(a,x*q,w*q,G)
                    for n in range(a+1,G+1):
                        assert not determinant([r[:n] for r in mat[:n]])
                continue
            assert determinant(direct(0,x,w,k))==pred%5!=0,(x,w,k,pred)
            checks+=1
    # The final 20-core, all phases. Phase selected by changing the
    # representative of x mod 625. Column test checked before output
    # multiplication at row a, unaffected by the output unit below degree q
    # once the degree-zero polynomial factor (1-T^4)^a is cancelled.
    for b in (1,2,3,4):
        a=20
        X=80815975750
        W=227374537250
        while pow(3,X+W,5)!=b:X+=625
        n=21 if b!=4 else 270
        H=direct(a,X,W,n)
        v=[comb(a-1+i//4,i//4)%5 if i%4==0 else 0 for i in range(a+1)]
        z=[sum(v[a-i]*H[i][j] for i in range(a+1))%5 for j in (0,1)]
        d=determinant(H)
        assert z==[b,b] and d==(1+b if b!=4 else 4),(b,n,z,d)
        print('phase',b,'direct matrix size',n,'det',d,'row a',z,flush=True)
    print('reduced full-shift determinants',checks,'pass',flush=True)


if __name__=='__main__':
    shifted()
    census()
