"""Residue classes and finite elimination for nonhalf mixed lists of gap >=3 at 7."""
from itertools import product
from functools import cache
from collections import Counter

p=7
N=7

def mul(a,b):
    return tuple(sum(a[j]*b[i-j] for j in range(i+1))%p for i in range(N))

def one(c=1):
    return (c,)+(0,)*(N-1)

@cache
def dig(g,b,n):
    if n==0:return one()
    if n>1:return mul(dig(g,b,n-1),dig(g,b,1))
    u=one()
    for a in [(4,),(2,6),(3,5)][g]:
        for j in range(1,a):
            h=pow(j,-1,p)
            u=mul(u,(1+b*h,h)+(0,)*(N-2))
    return u


def rows(k,x,y):
    U=[[0]*N for _ in range(N)]
    for b in range(7):
        a=mul(mul(dig(0,b,k),dig(1,b,x)),dig(2,b,y))
        if not any(a):continue
        for j in range(N):
            for i,v in enumerate(a):
                U[i][j]=(U[i][j]+v)%p
            a=tuple((b*z+t)%p for z,t in zip(a,(0,)+a))
    assert N<=12
    for i in range(6,N):
        U[i]=[(z+4*(k+2*x+2*y)*t)%p for z,t in zip(U[i],U[i-6])]
    return U


def det(U,n):
    a=[r[:n] for r in U[:n]]
    v=1
    for j in range(n):
        pivot=next((i for i in range(j,n) if a[i][j]%p),None)
        if pivot is None:return 0
        if pivot!=j:
            a[j],a[pivot]=a[pivot],a[j]
            v=-v
        v=v*a[j][j]%p
        for i in range(j+1,n):
            t=a[i][j]*pow(a[j][j],-1,p)
            a[i]=[(x-t*y)%p for x,y in zip(a[i],a[j])]
    return v


def rank(a):
    A=[r[:] for r in a]
    h=0
    for i in range(len(A[0])):
        z=next((k for k in range(h,len(A)) if A[k][i]%7),None)
        if z is None:continue
        A[h],A[z]=A[z],A[h]
        for j in range(h+1,len(A)):
            t=A[j][i]*pow(A[h][i],-1,7)
            A[j]=[(x-t*y)%7 for x,y in zip(A[j],A[h])]
        h+=1
    return h


def center(U):
    return [[(t-row[0]*pow(U[0][0],-1,7)*U[0][j])%p for j,t in enumerate(row)] for row in U]


def extent(C,r):
    n=r-1
    while n<N-1 and rank([a[1:n+1] for a in C[r:n+2]])==n+2-r:n+=1
    return n


def test2():
    out=[]
    for k,x,y in cases():
        U=rows(k,x,y)
        if not U[0][0] or not any(a%7 for a in (k,x,y)):continue
        C=center(U)
        q,r=U[1][0],U[2][0]
        A,B,D=C[1][1],C[1][2],C[2][1]
        if A or B*D or not (q or B*r) or det(U,4):continue
        n=extent(C,2)
        units=[i for i in range(7) if det(U,i+1)]
        f=next((i for i in range(1,7) if U[i][0]),7)
        h=n+1
        D1=max((i+1 if i<h else h-(i-h)*(i-h+1)//2) for i in units)
        if D1>=2 or f<D1:continue
        D2=max(max(t*2-t*(t-1)//2+max(t*i-i*(i+1)//2,0) for t in [min(i+2,h)]) for i in units)
        if q and any(C[i][1] for i in range(1,D2-1) if i<=6):continue
        out.append((k,x,y,n,units,f))
    return out


def cases():
    # x>=7, only digits 0,1, x and k mod 6 occur via 4^k 5^x.
    for k,x,y in product(range(7),range(7,49),range(7)):
        yield k,x,y
    # x<7, y>=7. Digit 2 may contribute. Pair y at digit 2 has residue -1.
    for x,k,y in product(range(7),range(42),range(7,21)):
        yield k,x,y
    # x,y<7 imply k>=7 when d>50.
    for k,x,y in product(range(7,49),range(7),range(7)):
        if x or y:yield k,x,y


def scan():
    counts=Counter()
    picked={r:[] for r in range(3,8)}
    small={}
    for k,x,y in cases():
        U=rows(k,x,y)
        if not U[0][0] or not any(a%7 for a in (k,x,y)):continue
        C=center(U)
        units=[i for i in range(7) if det(U,i+1)]
        f=next((i for i in range(1,7) if U[i][0]),7)
        counts[f]+=1
        assert f<=6
        for R in picked:
            H=1+extent(C,R)
            D=max(i+1 if i<H else H-(i-H)*(i-H+1)//2 for i in units)
            if D>=R or f<D:continue
            picked[R].append((k,x,y,H,D,f))
            if (k,x,y)==(4,45,3):
                assert H>=4 and 6 in units and C[3][1]*U[1][0]%7!=0
                continue
            if (k,x,y)==(3,7,6):
                assert R>=5 and f==4
                continue
            assert x<7 and y<7 and k>42
            tag=(k,x,y)
            m=max(i for i in units if i<3+2*(k==48))
            if k==44 and y==2:m=2
            # Only the listed m and the lower bound on H will be used.
            assert m<=3 and m in units
            if tag in small:
                m0,H0=small[tag]
                assert m0==m
                H=min(H,H0)
            small[tag]=(m,min(5,H))
    print('Least nonzero row, nonmultiple cases',dict(counts))
    print('Thresholds 3..7, residual counts',[len(v) for v in picked.values()])
    assert [len(v) for v in picked.values()]==[8,8,10,10,10]
    for r in (3,4,5):
        print(r,'residual k,x,y,H,D,f',picked[r])
    assert all([x[:3] for x in picked[r]]==[x[:3] for x in picked[5]] for r in (6,7))
    return small


def high():
    global N
    N=11
    dig.cache_clear()
    for mode in (0,1):
        if mode==0:
            triples=((3+42*a,7+42*b+294,6+42*c) for a,b,c in product(range(7),repeat=3))
        else:
            triples=((3+21*a,7,6+7*c) for a,c in product(range(14),repeat=2))
        results=Counter()
        for k,x,y in triples:
            U=rows(k,x,y)
            C=center(U)
            n=extent(C,5)
            m=next(j for j in (7,8,9,10) if det(U,j+1))
            assert n>=m and U[4][0]==6
            results[m]+=1
        print('Wide class,',('x>=14','x=7')[mode],dict(results))
        assert results==({7:294,8:49},{7:168,8:14,10:14})[mode]
    N=7
    dig.cache_clear()


def main():
    from mixed_digits import splits,layer,check_logs
    check_logs()
    small=scan()
    high()
    stages=[]
    for (k,x,y),(m,H) in sorted(small.items()):
        for other in splits(x,y):
            for s in range(1,8):
                if not layer(k,other,m,H,s):
                    break
            else:
                raise AssertionError((k,other,m,H))
            q=min(H,m+s)
            D=q*s-(q-m)*(q-m-1)//2
            print('Eliminated k,x,y,counts,m,H,s,D',k,x,y,other,m,H,s,D)
            stages.append((s,D))
    print('Total splits',len(stages),'max s and D',max(stages))
    assert len(stages)==19 and max(stages)==(7,18)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run with assertions enabled.')
    main()
