"""Independent reference computation: no import of exchange.py or old sieves."""
from functools import lru_cache
from math import gcd,prod
from collections import Counter
from itertools import product

def need(ok,*args):
    if not ok:raise ValueError(args)
def order(x):
    if not x:return 1000
    i=0
    while x%5==0:x//=5;i+=1
    return i

def div(m):
    return (q for q in range(1,m) if m%q==0)

@lru_cache(None)
def J(m,u):
    return m**u-sum(J(q,u) for q in div(m))

@lru_cache(None)
def unit(m):
    x,r=divmod(m**m,prod(unit(d) for d in div(m)))
    need(r==0)
    return x

@lru_cache(None)
def coeff(m,u):
    if u!=1:return J(m,u)-J(m,1)
    w=unit(m)**4
    need(w%5==1)
    M=5**20
    t=(w-1)//5*pow(w+1,-1,M)%M
    # Twice the odd part of the series at t=(w-1)/(5(w+1)).
    return 2*sum(5**(i-1-order(i))*pow(t,i,M)*pow(i//5**order(i),-1,M)
                 for i in range(1,26,2))%M

def evaluate(C,free,u):
    return sum(coeff(m,u) for m in C)+sum(k*coeff(m,u) for m,k in zip((2,3,4),free))

C=(6,6,6,8,9,12,12,13,16,17,18,18,19,24)
a=20
mod=5**a
U=tuple(range(1,a,2))
A=tuple([coeff(t,u) for t in (2,3,4)]+[-evaluate(C,(),u)] for u in U)

def threshold(mask):
    req=[a]
    for u in U[1:]:
        jmask=(mask^(mask>>u))&((1<<(a-u))-1)
        fee=(u-1-order(u-1) if u%4==1 else u)-order(u)
        j=(jmask&-jmask).bit_length()-1 if jmask else a
        req.append(max(0,a+1-j-fee))
    return tuple(req)

def triangular(req):
    R=[[s*5**(a-k)%mod for s in v] for v,k in zip(A,req) if k]
    piv=[]
    for i in range(3):
        v,b,c=min(((order(R[r][j]),r,j) for r in range(i,len(R)) for j in range(3) if j not in piv),
                  default=(1000,0,0))
        if v>=a:break
        R[i],R[b]=R[b],R[i]
        q=5**v
        inv=pow(R[i][c]//q,-1,mod)
        r=R[i]=[x*inv%mod for x in R[i]]
        if r[3]%q:return None
        piv.append(c)
        for k in range(i+1,len(R)):
            need(R[k][c]%q==0)
            m=R[k][c]//q
            if m:R[k]=[(s-t*m)%mod for s,t in zip(R[k],r)]
    if any(row[-1] for row in R[len(piv):]):return None
    return R,piv

def kernel(R,piv):
    # Homogeneous generators in (Z/5^20)^3, from the triangular form.
    for k in range(3):
        h=piv.index(k) if k in piv else len(piv)
        x=[0,0,0]
        x[k]=mod//R[h][k] if k in piv else 1
        for i in range(h-1,-1,-1):
            v=-sum(t*z for t,z in zip(R[i],x))
            p=R[i][piv[i]]
            need(v%p==0)
            x[piv[i]]=v//p%(mod//p)
        need(all(sum(t*z for t,z in zip(r,x))%mod==0 for r in R))
        yield x

def main():
    counts=Counter()
    for m in C:
        for i in range(1,m):
            if gcd(i,m)==1:
                if i%5==0:counts[(i//5*pow(m,-1,5))%5]+=1
    need(counts=={1:5,2:5,3:5,4:5})
    B={}
    good=[]
    for mask in range(1,1<<a,4):
        r=threshold(mask)
        if r not in B:B[r]=triangular(r)
        if B[r] is not None:good.append(mask)
    print('ALL WORDS',2**(a-2),'distinct systems',len(B),'passing',len(good))
    print('Passing in degree order',[bin(m)[2:].zfill(a)[::-1] for m in good])
    need(good==[174805,699093],good)
    x=(58064214413230,91215232285488,16586605142368)
    y=(45857183163230,65122702988613,8346859048618)
    for v in (x,y):
        vals=[min(a,order(evaluate(C,v,u))) for u in U]
        print('representative',v,'valuations',vals)
        for mask in good:
            need(all(t>=k for t,k in zip(vals,threshold(mask))))
    print('coordinate differences',[order(t-z) for t,z in zip(x,y)])
    need(min(order(t-z) for t,z in zip(x,y))==16)
    for mask in good:
        req=threshold(mask)
        gen=list(kernel(*B[req]))
        projections=[lambda t:t[0],lambda t:t[1],lambda t:t[2],lambda t:t[1]+t[2]]
        prec=[min([a]+[order(f(t)) for t in gen]) for f in projections]
        print('required',req,'sharp coordinate digits x,y,z,y+z',prec,
              'residues',[f(x)%(5**p) for f,p in zip(projections,prec)])
        need(min(prec[:3])==16)
    print('PASS')
if __name__=='__main__':main()
