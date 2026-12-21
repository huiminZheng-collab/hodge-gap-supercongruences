"""Fixed w=1,...,5 with unbounded x. Standard library only."""
from functools import lru_cache
from fractions import Fraction
from math import comb,gcd
from collections import Counter

def demand(t,*data):
    if not t:raise ArithmeticError(data)

def vmul(a,b,n,p):
    return [(sum(a[j]*b[i-j] for j in range(i+1)))%p for i in range(n)]


@lru_cache(None)
def orbit_power(p,m,b,e,n):
    if not e:
        return [1]+[0]*(n-1)
    if e==1:
        val=[1]+[0]*(n-1)
        for u in range(1,m):
            if gcd(u,m)!=1:
                continue
            L=(u*pow(m,-1,p)-1)%p
            for i in range(1,L+1):
                s=pow(i,-1,p)
                val=[((1+b*s)*r+s*t)%p for r,t in zip(val,[0]+val)]
        return val
    small=orbit_power(p,m,b,e//2,n)
    sq=vmul(small,small,n,p)
    return vmul(sq,orbit_power(p,m,b,1,n),n,p) if e%2 else sq


def low(p,x,y,z,n):
    d=x+2*y+2*z
    demand(n<=(d-1)//2)
    H=[[0]*n for _ in range(n)]
    power=p
    while power<=n:power*=p
    e=-d*pow(2,-1,power)%power
    output=[(-1)**(i//(p-1))*comb(e,i//(p-1))%p
            if i%(p-1)==0 else 0 for i in range(n)]
    for b in range(p):
        f=output
        for m,k in ((2,x),(3,y),(4,z)):
            f=vmul(f,orbit_power(p,m,b,k,n),n,p)
        for j in range(n):
            for i,r in enumerate(f):
                H[i][j]=(H[i][j]+r)%p
            f=[(r*b+t)%p for r,t in zip(f,[0]+f)]
    return H


def leads(p,H):
    A=[r[:] for r in H]
    ids=list(range(len(H)))
    high=-1
    for j in range(len(A)):
        nz=[i for i in range(j,len(A)) if A[i][j]]
        if not nz:return
        i=min(nz,key=lambda i:ids[i])
        high=max(high,ids[i])
        if j==high and j:
            yield j+1
        A[j],A[i]=A[i],A[j]
        ids[j],ids[i]=ids[i],ids[j]
        inv=pow(A[j][j],-1,p)
        for l in range(j+1,len(A)):
            c=A[l][j]*inv%p
            if c:A[l]=[(a-c*b)%p for a,b in zip(A[l],A[j])]


def cutoff(p,x,y,z,n):
    H=low(p,x,y,z,min((x+2*y+2*z-1)//2,n))
    for k in leads(p,H):
        if H[1][0] or (not H[0][0] and H[0][1]):
            return k
        if len({r[1]*pow(r[0],-1,p)%p for r in H[:k] if r[0]})>1:
            return k
    return 0


def diff(x,y):
    def a(j):
        half=Fraction(comb(2*j,j),4**j)
        pair=Fraction(comb(2*j,j)*comb(3*j,j),27**j) if y else Fraction(
            comb(2*j,j)*comb(4*j,2*j),64**j)
        return half**x*pair
    t=sum(a(j+5)/a(1)-a(j) for j in range(5))
    return t.numerator*pow(t.denominator,-1,125)%125


def main():
    hist=Counter()
    for x in range(49):
        for w in range(1,6):
            if x+2*w<5:continue
            for y in range(w+1):
                p=next(p for p in (5,7,13,11)
                       if cutoff(p,x,y,w-y,25 if p==5 else 6))
                hist[p]+=1
    print("small",sum(hist.values()),sorted(hist.items()))
    for w in range(1,6):
        rem=[x for x in range(100) if not cutoff(5,100+x,0,w,25)]
        print("w",w,"remaining x",rem)
        demand(rem=={1:[22,23,24,82,83,84],4:[17],5:[10,15,20,35]}.get(w,[]))
    cnt=0
    for w in (4,5):
        for y in range(w+1):
            for x in range(49,91):
                if w==4 and x%2==0:continue
                demand(cutoff(7,x,y,w-y,6))
                cnt+=1
    print('p=7 w=4,5',cnt)
    for p,y,m in ((7,0,2),(13,1,4)):
        xs=[x for x in range(49,49+p*(p-1)) if x%m==m-1]
        demand(all(cutoff(p,x,y,1-y,6) for x in xs))
        print('p',p,'y',y,'exponents',len(xs))
    for x in (22,24,82,84):
        vals=[]
        for y in (0,1):
            H=low(5,x+100,y,1-y,3)
            demand(2 in list(leads(5,H)) and H[2][0]==H[1][0]==0)
            t=diff(x+100,y)
            demand(t%25==0 and t)
            vals.append(t)
        print("x",x,"V(1)-V(0) mod 125",vals)
    print("PASS")


if __name__=='__main__':main()
