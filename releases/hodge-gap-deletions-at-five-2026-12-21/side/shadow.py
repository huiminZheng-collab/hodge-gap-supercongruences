"""Prime-field computations for the two-orbit theorem, including the lifted detector."""
from math import comb,gcd
from collections import Counter
from functools import lru_cache


def demand(test, *data):
    if not test:
        raise ArithmeticError(data)


def conv(A,B,p,n):
    return [sum(A[j]*B[i-j] for j in range(i+1))%p for i in range(n)]


@lru_cache(None)
def digit(p,m,b,a,n):
    # Multiply the individual factors at X+b, no compression of the period here.
    v=[1]+[0]*(n-1)
    for _ in range(a):
        for u in range(1,m):
            if gcd(u,m)>1:
                continue
            endpoint=(u*pow(m,-1,p)-1)%p
            for j in range(1,endpoint+1):
                z=pow(j,-1,p)
                v=[((1+b*z)*v[i]+(v[i-1]*z if i else 0))%p for i in range(n)]
    return v


def matrix(p,x,y,z,n):
    rows=[[0]*n for _ in range(n)]
    C=[0]*n
    for b in range(p):
        f=conv(digit(p,2,b,x,n),digit(p,3,b,y,n),p,n)
        f=conv(f,digit(p,4,b,z,n),p,n)
        for i in range(n):
            C[i]=(C[i]+b*f[i])%p
        for j in range(n):
            for i in range(n):
                rows[i][j]=(rows[i][j]+f[i])%p
            f=[(u+b*v)%p for u,v in zip([0]+f,f)]
    return rows,C


def det(A,p):
    a=[row[:] for row in A]
    d=1
    for i in range(len(a)):
        j=next((j for j in range(i,len(a)) if a[j][i]%p),None)
        if j is None:return 0
        if i!=j:
            d*=-1
            a[i],a[j]=a[j],a[i]
        d=d*a[i][i]%p
        for j in range(i+1,len(a)):
            z=a[j][i]*pow(a[i][i],-1,p)%p
            a[j]=[(v-z*u)%p for u,v in zip(a[i],a[j])]
    return d%p


def cutoff(p,x,y,z,n):
    H,_=matrix(p,x,y,z,n)
    G=(x+2*y+2*z-1)//2
    for k in range(2,min(n,G)+1):
        if not det([r[:k] for r in H[:k]],p):
            continue
        if H[1][0] or (H[0][1] and H[0][0]==0):
            return k
        ratios={r[1]*pow(r[0],-1,p)%p for r in H[:k] if r[0]}
        if len(ratios)>1:
            return k
    return 0


def test5(W):
    kmax=min(4,W-1)
    H,C=matrix(5,0,0,W,kmax)
    A=[r[0] for r in H]
    for k in range(2,kmax+1):
        z=det([r[:k] for r in H[:k]],5)
        if not z:continue
        if not A[0]:
            demand(C[0])
            return k,0,z
        for i in range(1,k):
            ob=A[i]*(A[0]*C[i]-A[i]*C[0])%5
            if ob:return k,i,z
    return None


def shadow_block(n):
    def bc(k,j):
        return comb(j,k) if 0<=k<=j else 0
    def entry(i,j):
        a,b=[1,2,1],[1,2,2]
        return sum(a[t]*(i==j+t)+b[t]*bc(i-t,j) for t in range(3))%5
    return [[entry(i,j) for j in range(n)] for i in range(n)]


def main():
    cnt=Counter()
    for y in range(48):
        for z in range(48):
            if y+z<3:continue
            k=cutoff(7,0,y,z,6)
            demand((k==0)==(y%7==z%7==0),y,z,k)
            cnt[k]+=1
    print('p=7 sizes',sorted(cnt.items()),'total',sum(cnt.values()))
    keys=[]
    for w in range(3,24):
        if cutoff(5,0,0,w,4)==0:
            keys.append(w)
    demand(keys==[5,10,15,20],keys)
    print('p=5 w survivors',keys)
    for W in range(4,24):
        if W%5:
            v=test5(W)
            if W==11:
                demand(v==(4,2,3),W,v)
                a,_=matrix(5,0,0,W,3)
                demand(det(a,5)==0)
            demand((v is None)==(W==16),W,v)
            print('W',W,'(k,i,det)',v)
    for Q in (5,25,125):
        z=det(shadow_block(Q+2),5)
        print('Q',Q,'shadow determinant',z)
        demand(z)
    for W,Q in [(16,5),(36,5),(56,5),(76,25),(96,5)]:
        k=Q+2
        a,c=matrix(5,0,0,W,k)
        factor=[comb(W+i//4-1,i//4)%5 if i%4==0 else 0 for i in range(k)]
        H=conv([r[0] for r in a],factor,5,k)
        I=conv(c,factor,5,k)
        U=(W-1)//Q
        demand(det(a,5) and (H[-1]-I[-1])%5==(2+4*U)%5 and I[-1]==(-2+4*U)%5)
        print('W',W,'k',k,'A_i,C_i',H[-1],I[-1])
    print('PASS')


if __name__=='__main__':main()
