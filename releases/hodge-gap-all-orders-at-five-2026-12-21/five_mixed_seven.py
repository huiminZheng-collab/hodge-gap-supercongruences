"""Exclusion in the first repeated five-row block at quinary gap >=7."""

if not __debug__:
    raise RuntimeError("Run without Python optimization or use replay.py")

from transfer_check import weights,iterate,vp,mul,power,add,digits
from functools import lru_cache
class Search:
 def __init__(self,D):
    self.D=D
    self.M=5**D
    def inv(f):
        h=[pow(f[0],-1,self.M)]
        for i in range(1,D):
            h.append(-sum(h[i-j]*f[j] for j in range(1,i+1))*h[0]%self.M)
        return tuple(h)
    self.labels=[]
    for h,r,t in zip(digits(5,D,2)[:2],digits(5,D,3)[:2],digits(5,D,4)[:2]):
        self.labels.append((power(mul(h,inv(t),self.M),5,self.M),power(t,500,self.M),power(mul(r,inv(t),self.M),25,self.M)))
 @lru_cache(None)
 def pow(self,t,i,k):
    return power(self.labels[t][i],k,self.M)
 def terms(self,K,n,b):
    return [mul(mul(self.pow(t,0,K),self.pow(t,1,n),self.M),self.pow(t,2,b),self.M) for t in range(2)]

from itertools import product
from math import comb,factorial
def lattice(n):
 return [(a,b,c) for a in range(n+1) for b in range(n+1-a) for c in range(n+1-a-b)]
def sample(z,h,n,b,S):
    W=z.terms(1+5*h,n,b)
    return iterate(5,z.D,W,S)
def shifted(data,M,n):
    I=lattice(n)
    out={i:0 for i in I}
    for i in I:
        mult=0
        for q in product(*(range(x+1) for x in i)):
            c=(-1)**(sum(i)-sum(q))
            for x,y in zip(i,q): c*=comb(x,y)
            mult+=c*data[q]
        c=mult%M
        if not c:continue
        assert n<=4
        terms={(0,0,0):c}
        for a,k in enumerate(i):
            for l in range(k):
                nxt={}
                for idx,y in terms.items():
                    ind=list(idx);ind[a]+=1;ind=tuple(ind)
                    y=y*pow(l+1,-1,M)%M
                    nxt[ind]=nxt.get(ind,0)+y
                    nxt[idx]=nxt.get(idx,0)-l*y
                terms=nxt
        for idx,y in terms.items():out[idx]=(out[idx]+y)%M
    return out

def box(needs,start,digit):
    z=Search(max(needs))
    n=(z.D-1)//(3+digit)
    idx=lattice(n)
    vals={}
    for p in idx:
        args=tuple(x+5**digit*y for x,y in zip(start,p))
        vals[p]=sample(z,*args,len(needs))
    equations=[]
    for s,D in enumerate(needs):
        for j in range(1,D):
            f=shifted({p:v[s][j] for p,v in vals.items()},5**D,n)
            if any(f.values()):
                scale=min(D,min(vp(x,5) for x in f.values() if x))
                equations.append(({p:y//5**scale for p,y in f.items() if y},D-scale))

    return equations

def reduce(b):
    M=max(d for f,d in b)
    I=sorted({i for f,d in b for i in f},key=lambda i:(sum(i),i))
    A=[[f.get(i,0)*5**(M-d)%5**M for i in I] for f,d in b]
    pivot=[]
    for _ in range(len(A)):
        nz=[(vp(x,5),I[j],t,j) for t,r in enumerate(A) for j,x in enumerate(r) if x%5**M]
        if not nz:break
        v,m,t,j=min(nz)
        row=A.pop(t)
        den=5**v;P=5**M
        x=pow(row[j]//den,-1,P)
        row=[y*x%P for y in row]
        A=[[ (u-r[j]//den*y)%P for u,y in zip(r,row)] for r in A]
        pivot.append(({i:y//den for i,y in zip(I,row) if y},M-v))
    return pivot
def roots(b):
    return [r for r in product(range(5),repeat=3)
       if all(sum(y*r[0]**i*r[1]**j*r[2]**k for (i,j,k),y in f.items())%5==0 for f,d in b)]

def move(b,r):
    out=[]
    for f,d in b:
        t={}
        for i,val in f.items():
            for j in product(*(range(u+1) for u in i)):
                z=val
                for x,y,l in zip(i,j,r):z*=comb(x,y)*l**(x-y)*5**y
                t[j]=(t.get(j,0)+z)%5**d
        if not any(t.values()):continue
        v=min(vp(z,5) for z in t.values() if z)
        assert v>=1
        out.append(({i:z//5**v for i,z in t.items() if z},d-v))
    return out

def first():
    kept=[]
    for k,t in [(1,19),(6,14),(11,9),(16,4)]:
        for i,j,U in product(range(5),repeat=3):
            K,T=k+20*i,t+20*j
            W=weights(5,6,[(2,K*5),(3,U*5),(4,(T-U)*5)])[:2]
            if all((W[0][n]+W[1][n])%5**(n+3)==0 for n in range(1,4)):
                kept.append((K,T,U))
    print("initial residues",len(kept))
    assert sorted(kept)==[(i,100-i,0) for i in range(1,100,5)]

def solve():
    origin=(0,0,0)
    exponent=0
    for needs,cap in [([6,11],2),([6,11,18],6),([6,11,18,25],7)]:
        print("orders",needs,"origin",origin,"power",exponent)
        b=box(needs,origin,exponent)
        while exponent<cap:
            p=reduce(b)
            residues=roots(p)
            print("  exponent",exponent,"admissible next digits",residues)
            if not residues:
                assert exponent==6 and origin==(11874,0,0)
                return
            assert len(residues)==1
            r=residues[0]
            origin=tuple(x+5**exponent*y for x,y in zip(origin,r))
            exponent+=1
            b=move(p,r)
    raise AssertionError("some class survived")

if __name__=="__main__":
    first()
    solve()
