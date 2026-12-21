"""Independent check for the low-weight mixed core census and the two singular rays.
No imports from either release, no use of logarithmic rows or Jordan totients.
P(T) from the original rising products by Newton interpolation, p=5.
"""
from math import gcd,prod,factorial
from itertools import combinations_with_replacement
from collections import Counter
from functools import cache
if not __debug__: raise ValueError("enable assertions")

@cache
def nums(m):
    return tuple(i for i in range(1,m) if gcd(i,m)==1)
@cache
def roots(m):
    return tuple(i//5*pow(m,-1,125)%125 for i in nums(m) if i%5==0)
@cache
def count(m,t):
    return sum((i-t*m)%5==0 for i in nums(m))

def poly(r):
    a=[1]
    for x in r:
        a=[(v*x+w)%125 for v,w in zip(a+[0],[0]+a)]
    return a

den=[]
for m in range(6,3600):
    if m%5==0: continue
    if sum(gcd(i,m)==1 for i in range(1,1+m//5))<=10:
        den.append(m)
assert all(count(m,4)>0 or m in (6,12) for m in den)

def usual(a,prefix=(),lo=0):
    if a==0:
        if prefix[0]!=prefix[-1]:
            yield prefix
        return
    for i in range(lo,len(den)):
        m=den[i]; t=len(roots(m))
        if t<=a:yield from usual(a-t,prefix+(m,),i)

# Inverse search, fixing the smallest remaining root at each step.
@cache
def decomp(r):
    if not r: return {()}
    out=set()
    for m in den:
        s=list(r)
        if r[0] not in [x%5 for x in roots(m)]: continue
        for v in roots(m):
            if v%5 not in s: break
            s.remove(v%5)
        else:
            for t in decomp(tuple(s)):
                out.add(tuple(sorted((m,)+t)))
    return out

def support(a,Q):
    I=[i for i in range(2,a) if Q[i]%5]
    if 2 in I or len(set(i&1 for i in I))>1:return -1
    return max(I,default=0)
def second(a,Q,h):
    if (Q[2]-5*a*Q[1])%25: return -1
    if h:
        if h%2==0 and Q[3]%25: return -1
        if h%2==1 and h>=5 and (Q[4]-5*a*Q[3])%25:return -1
        return h
    I=[i for i in range(3,a-1) if Q[i]%25]
    if len(set(i&1 for i in I))>1:return -1
    return max(I,default=0)

MOD=5**18
M=5**15
def unit(x):
    v=0
    while x%5==0:v+=1; x//=5
    return x,v
@cache
def zero(m):
    # sample all original coefficients A_m(t), separating valuations and units
    A=[(1,0)]
    for t in range(85):
        b,v=A[-1]
        c,r=unit(m*(t+1))
        b=b*pow(c,-len(nums(m)),MOD)%MOD
        v-=len(nums(m))*r
        for j in nums(m):
            c,r=unit(m*t+j)
            b=b*c%MOD;v+=r
        A.append((b,v))
    S=[]
    for t in range(18):
        b,v=A[5*t];c,r=A[t]
        assert v==r
        S.append(b*pow(c,-1,MOD)%MOD)
    # Newton interpolation: degree>=18 absent mod 5^18, loss <= v(17!)=3.
    ans=[0]*11; falling=[1]
    for j in range(18):
        m0,v=unit(factorial(j))
        z=S[0]*pow(m0,-1,MOD)%MOD
        assert z%(5**v)==0
        for i,c in enumerate(falling[:11]):ans[i]=(ans[i]+c*(z//5**v))%M
        S=[(y-x)%MOD for x,y in zip(S,S[1:])]
        falling=[b-j*c for b,c in zip([0]+falling,falling+[0])]
    assert ans[0]==1 and all(x%(5**i)==0 for i,x in enumerate(ans))
    assert all(sum((-1)**j*ans[j]*ans[k-j] for j in range(k+1))%M==0 for k in range(1,11))
    return tuple(ans)

@cache
def beta(m):
    return prod(j*pow(m,-1,25) for j in nums(m) if j%5)%25
def mul(x,y):
    return tuple(sum(x[j]*y[k-j] for j in range(k+1))%M for k in range(11))
one=(1,)+(0,)*10
@cache
def power(m,e):
    if not e:return one
    if e==1:return zero(m)
    if e%2:return mul(zero(m),power(m,e-1))
    return mul(power(m,e//2),power(m,e//2))
def raw(a,C,H,Q):
    h0=support(a,Q)
    Xc=sum(count(m,3) for m in C);Wc=sum(count(m,4) for m in C)
    core=one
    for m in C:core=mul(core,zero(m))
    B=prod(beta(m) for m in C)%25
    D=zero(3)[1]-zero(4)[1]
    assert D%25==0 and D%125
    p=5**a;n=p//5
    tries=0
    for e in range(1,a+1):
        for eps in (0,1):
            x=eps*5**e-Xc;w=(2-eps)*5**e-Wc
            if x<0 or w<0:continue
            b0=(B*pow(beta(2),x,5)*pow(beta(4),w,5))%5
            assert b0==4 and beta(3)%5==beta(4)%5
            r=-p*b0*Q[1]-core[1]-x*zero(2)[1]-w*zero(4)[1]
            if r%25:continue
            y=r//25*pow(D//25,-1,n)%n
            if y>w:continue
            tries+=1
            z=w-y
            b=B*pow(beta(2),x,25)*pow(beta(3),y,25)*pow(beta(4),z,25)%25
            P=mul(mul(core,power(2,x)),mul(power(3,y),power(4,z)))
            # Test the actual first two shifted terms, with a forced equality
            # edge for each failed crossing. The ray phase has X=0 mod 5.
            blocks=list(range(a))
            for i in range(1,a):
                for j in range(i):
                    t=5**j*P[i-j]+p*b*(Q[i]+5*(j-a)*Q[i-1])
                    mod=25*p if a==8 and h0==4 and i==5 and j in (1,4) else 5*p
                    if t%mod:
                        blocks=[blocks[j] if v==blocks[i] else v for v in blocks]
            assert blocks[0]==blocks[1],(a,C,H,Q,e,eps,x,y,z)
    return tries

def main():
    for a in range(2,6):
        C=list(usual(a))
        assert len(C)==[28,152,592,1978][a-2]
        print('weight',a,'mixed',len(C),flush=True)
    for a in range(6,12):
        rows=Counter(); survivors=Counter(); tries=0; empty=[]
        for r in combinations_with_replacement(range(5),a):
            h=support(a,poly(r))
            if h<0:continue
            for C in decomp(r):
                if C[0]==C[-1]: continue
                Q=poly([v for m in C for v in roots(m)])
                assert support(a,Q)==h
                if a==6 and h==0: empty.append(C);continue
                rows[h]+=1
                if a<=7:assert h==5
                H=second(a,Q,h)
                if H<0:continue
                if a in (6,10,11):assert H>=5
                survivors[H]+=1
                tries+=raw(a,C,H,Q)
        assert sum(rows.values())==[271,486,501,2838,1556,14930][a-6]
        assert sum(survivors.values())==[5,18,16,123,59,584][a-6]
        if a==6:
            assert sorted(empty)==sorted([(7,)*k+(12,)*(4-k)+(42,) for k in range(5)])
            q=poly([v for m in (7,7,12,12,42) for v in roots(m)])
            assert q[3]==75
        print('weight',a,'first',sorted(rows.items()),'second',sorted(survivors.items()),
              'direct raw tests',tries,'remaining',0,flush=True)
    print('PASS')
if __name__=='__main__':main()
