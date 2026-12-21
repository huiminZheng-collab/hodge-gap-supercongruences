"""Independent checks of the ordinary empty-core theorem. Standard library."""
from fractions import Fraction
from math import gcd, comb, factorial
from itertools import product
from functools import lru_cache
from collections import Counter
if not __debug__:raise RuntimeError('enable assertions')


def val(x):
    assert x
    t=0
    while x%5==0:
        t+=1
        x//=5
    return t


def mul(a,b,n=6,m=25):
    return [sum(a[j]*b[i-j] for j in range(i+1)
                if j<len(a) and i-j<len(b))%m for i in range(n)]


def translate(p,b):
    return [sum(comb(i,j)*b**(i-j)*p[i] for i in range(j,len(p)))%25
            for j in range(len(p))]


def unitinv(p):
    v=[pow(p[0],-1,25)]
    for i in range(1,len(p)):
        v.append(-v[0]*sum(p[i-j]*v[j] for j in range(i))%25)
    return v


@lru_cache(None)
def coef(m,k):
    f=Fraction(1)
    for r in range(1,m):
        if gcd(r,m)==1:
            for j in range(k):
                f*=Fraction(r+m*j,m*(j+1))
    return f


def weight(m,b):
    # Interpolate phi_{m,b}(5T) modulo 5^10 from 16 samples.
    a=[coef(m,5*k+b)/coef(m,k) for k in range(16)]
    f=[0]*6
    p=[1]
    for i in range(16):
        z=a[0]/factorial(i)
        for j,t in enumerate(p[:6]):
            f[j]+=t*z
        p=[t-i*u for t,u in zip([0]+p,p+[0])]
        a=[y-x for x,y in zip(a,a[1:])]
    out=[]
    for i,z in enumerate(f):
        z/=5**i
        assert z.denominator%5
        out.append(z.numerator*pow(z.denominator,-1,25)%25)
    return out


WEIGHTS={(m,b):weight(m,b) for b in range(2) for m in (2,3,4)}


@lru_cache(None)
def power(m,b,x):
    if not x:return [1]+[0]*5
    return mul(power(m,b,x-1),WEIGHTS[m,b])


def digit(x,w,y=0):
    weights=[]
    for b in range(2):
        weights.append(mul(power(2,b,x),mul(power(3,b,y),power(4,b,w-y))))
    f,g=weights
    return [[(int(i>=j)*f[i-j]+sum(g[i-l]*comb(j,l) for l in range(min(j,i)+1)))%25
             for j in range(6)] for i in range(6)]


def inverse(A):
    n=len(A)
    B=[[x%5 for x in r[:n]]+[int(i==j) for j in range(n)] for i,r in enumerate(A)]
    for j in range(n):
        i=next((k for k in range(j,n) if B[k][j]),None)
        if i is None:return
        B[i],B[j]=B[j],B[i]
        inv=pow(B[j][j],-1,5)
        B[j]=[z*inv%5 for z in B[j]]
        for i in range(n):
            if i!=j:B[i]=[(z-B[i][j]*u)%5 for z,u in zip(B[i],B[j])]
    return [r[n:] for r in B]


def labels(D,k):
    L=inverse(D[:k])
    if L is None:return None
    ret=[]
    for tail in product((0,1),repeat=k-2):
        c=(1,0)+tail
        if all(sum(L[i][t]*c[t]*D[t][j] for t in range(k))%5==c[i]*int(i==j)
               for i in range(k) for j in range(i+1)):
            ret.append(''.join(map(str,c)))
    return ret


def stage_one():
    hit=[]
    for x,N in product(range(5),range(20)):
        if N%4==2:continue
        D=digit(x,N+20-x)
        for k in range(5,1,-1):
            labs=labels(D,k)
            if labs is None:continue
            if labs:hit.append((x,N))
            break
        else:
            raise AssertionError((x,N))
    assert hit==[(0,0),(0,5),(0,15),(1,0),(2,0),(2,1),(2,19),(3,0),(4,0)]
    for x,N in hit:
        D=digit(x,N+20-x)
        if x==0:assert inverse(D[:4]) is not None
        elif N:assert labels(D,5)==['10111']
        elif x==3:assert labels(D,5)==['10101']
        else:assert labels(D,4)==['1010']
    print("first digit",hit)


def next_digit():
    for phase in (1,19):
        hist=Counter()
        for x,w in product(range(2,100,5),range(6,106)):
            if (x+w)%20!=phase:continue
            for y in range(5):
                D=digit(x,w,y)
                inv=inverse(D[:5])
                h=sum(inv[4][j]*D[j][5] for j in range(5))%5
                chi=[1,0,1,1,1]
                corr=[[ (D[i][j]+(5*h*D[5][j] if i==4 else 0))%25 for j in range(5)] for i in range(5)]
                a=D[0][1]*pow(D[0][0],-1,25)%25
                lam=(D[0][1]+5*a*(D[1][1]-a*D[1][0]))*pow(D[0][0],-1,25)%25
                v=[(row[1]-lam*row[0])%25 for row in corr]
                # Entry (1,0) in the normalized equation, using E12 mod 5.
                e12=sum(inv[1][i]*chi[i]*D[i][2] for i in range(5))%5
                v[1]=(corr[1][0]-5*e12*corr[2][0])%25
                bad=next((i for i in (2,3,4,1) if v[i]),None)
                assert bad is not None,(x,w,y)
                hist[bad]+=1
        assert sum(hist.values())==500
        print("phase",phase,"first failing normalized row",sorted(hist.items()))


def logjet(p):
    # Nonconstant log coefficients in degrees less than 5.
    dp=[(j+1)*p[j+1]%25 for j in range(3)]
    return [0]+[v*pow(i,-1,25)%25 for i,v in enumerate(mul(dp,unitinv(p),3),1)]


def check_forms():
    J=[]
    for b in (0,1):
        h,k,l=(WEIGHTS[m,b] for m in (2,3,4))
        ratio=mul(k,unitinv(l))
        assert all((t-(i==0))%5==0 for i,t in enumerate(ratio))
        J.append([[v%5 for v in logjet(h)],[v%5 for v in logjet(l)],
                  [(t-(i==0))//5%5 for i,t in enumerate(ratio[:4])]])
    print("log and ratio rows",J)
    for c in (1,2,3):
        A=[]
        for j in range(3):
            a=[0]*j+[1]
            for i in reversed(range(j)):
                a[i]=-c*pow(1+c,-1,5)*sum(comb(t,i)*a[t] for t in range(i+1,j+1))%5
            A.append(a)
        def term(i,j,u):
            return (mul(J[0][u],A[j],4)[i]+c*mul(J[1][u],translate(A[j],1),4)[i])%5
        R={(i,j):[term(i,j,u) for u in range(3)] for i in range(1,4) for j in range(i)}
        print("c",c,"lower entries",R)
        for f in product((0,1),repeat=2):
            lab=(1,0)+f
            matrix=[v for (i,j),v in R.items() if lab[i]!=lab[j]]
            solutions=[list(u) for u in product(range(5),repeat=3)
                       if any(u) and all(sum(a*b for a,b in zip(u,r))%5==0 for r in matrix)]
            expected=[[x,5-x,0] for x in range(1,5)] if c==1 and lab[3]==0 else []
            assert solutions==expected,(lab,solutions)
    for w in range(5):
        G=[[1],[1]]
        for b in (0,1):
            for _ in range(w):G[b]=mul(G[b],[1,3*(-1)**b,2],4)
        def delta(i,j):
            return [sum(mul(mul(G[b],J[b][u],4),translate([0]*j+[1],b-3),4)[i]
                    for b in (0,1))%5 for u in (0,2)]
        rows=[delta(1,0),delta(3,0)]
        d20=sum(r[2] if len(r)>2 else 0 for r in G)%5
        if w==2:
            rows[1]=[(x-d20*3*y)%5 for x,y in zip(delta(2,1),delta(0,1))]
        assert inverse(rows) is not None
        print("w",w,"odd tests",delta(1,0),delta(3,0),"chosen",rows)


if __name__=='__main__':
    stage_one()
    next_digit()
    check_forms()
    print("PASS")
