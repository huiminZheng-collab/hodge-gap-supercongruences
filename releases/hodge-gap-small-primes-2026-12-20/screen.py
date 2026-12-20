"""Local target r=2. Filter the entire range, without using a global object."""
from global_check import cases, inventory, jets, primes, need
from math import gcd, comb
from collections import Counter
import sys

def qmat(v,p):
    q=[[0,0,0] for _ in range(3)]
    for j in range(3):
        for i in range(3):q[i][j]=sum(t[i] for t in v)%p
        if j<2:v=[(b*x,b*y+x,b*z+y) for b,(x,y,z) in enumerate(v)]
    return q
def det(q):
    (a,b,c),(d,e,f),(g,h,i)=q
    return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)
def coeffs(D,p):
    F=[1]
    for m in D:
        for a in range(1,m):
            if gcd(a,m)!=1:continue
            n=(a*pow(m,-1,p)-1)%p
            for j in range(1,n+1):
                u=pow(j,-1,p)
                F=[(x+u*y)%p for x,y in zip(F+[0],[0]+F)]
    return F
def trace(F,p,i,j):
    return -sum(F[l]*comb(l+j,i) for l in range(i+p-1-j,len(F),p-1) if l>=0)%p
def rank(M,p):
    k=0
    for j in range(len(M[0])):
        a=next((i for i in range(k,len(M)) if M[i][j]),None)
        if a is None:continue
        M[k],M[a]=M[a],M[k]
        t=M[k]; inv=pow(t[j],-1,p)
        for i in range(k+1,len(M)):
            c=M[i][j]*inv%p
            M[i]=[(x-c*y)%p for x,y in zip(M[i],t)]
        k+=1
    return k
def stage(D,p,d):
    # p>=5. D_0 is the terminal product, which is interpolated here at each b.
    v=jets(D,p)
    if not sum(t[0] for t in v)%p:return 0
    q=qmat(v,p)
    (x,y,z),(a,b,c),(h,k,l)=q
    if (x*b-y*a)%p or det(q)%p:return 1
    if not (a or b or c*h%p or c*k%p):return 2
    F=coeffs(D,p)
    need(q==[[trace(F,p,i,j) for j in range(3)] for i in range(3)],D,p)
    g=(d-1)//2; cols=g-int(d%2==0)
    if rank([[trace(F,p,i,j) for j in range(cols)] for i in range(g)],p)==cols:
        return 3
    if d<=p+4:return 4
    if (d-2)%p and d<p*p:
        def high(j):
            i=d-3
            return sum(trace(F,p,i-r*(p-1),j)*int(comb(d//2+r-1,r) if d%2==0 else
              __import__('math').prod((d+2*t)*pow(2*t+2,-1,p) for t in range(r)))
              for r in range(i//(p-1)+1))%p
        if d-3<p*(p-1) and (high(0) or high(1)):return 5
    return 6
def run(limit):
    pool=inventory(limit)
    totals=[0]*7
    for p in primes(5):
        if p>=limit:break
        orb=[x for x in pool if x[0]<p]
        count=[0]*7
        for d in range(max(7,p+1),limit+1):
            for D in cases(d,orb):
                s=stage(D,p,d);count[s]+=1
                if s==6:print('residual',p,d,D,flush=True)
        print('p',p,'count',sum(count),'by stage',count,flush=True)
        totals=[a+b for a,b in zip(totals,count)]
    print('total',sum(totals),'by stage',totals)
if __name__=='__main__':run(int(sys.argv[1]) if len(sys.argv)>1 else 24)
