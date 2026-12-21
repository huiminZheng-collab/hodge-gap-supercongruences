"""Independent check of two nonhomogeneous test cores at a=13.
For each prefix extension build each scaled row from its actual crossing.
Do not import the selection/graph algorithm for reference answers.
"""
import check_all as ref
from math import gcd
from itertools import product
from check_all import order,coeff,evaluate,need
from projection import analyze,EX1,EX2

def shape(C):
    q=[1]
    for m in C:
        for i in range(5,m,5):
            if gcd(i,m)!=1:continue
            r=(i//5)*pow(m,-1,5)
            q=[(r*b+c)%5 for b,c in zip(q+[0],[0]+q)]
    return q

def reference(C,beta):
    n=13;M=5**n
    ref.mod=M
    ref.a=n
    q=shape(C)
    h=max(i for i in range(2,n) if q[i])
    need(len(q)==n+1 and h%2==1)
    rows={s:[coeff(m,s) for m in (2,3,4)]+[evaluate(C,(),s)] for s in range(1,n,2)}
    basis=[];count=0
    for tail in product((0,1),repeat=n-h-1):
        word=(1,)+(0,)*h+tail
        A=[]
        for i in range(1,n):
            for j in range(i):
                if word[i]==word[j]:continue
                s=i-j
                if s%2==0:
                    need(q[i]%5==0)
                    continue
                if s==1:
                    u=-1;k=1
                elif s%4==1:
                    u=pow(s*(s-1)//5**order(s*(s-1)),-1,5)
                    k=s-1-order(s*(s-1))
                else:
                    u=-2*pow(s//5**order(s),-1,5)
                    k=s-order(s)
                r=[u*5**(k+j-1)*t%M for t in rows[s]]
                r[3]=(-r[3]-beta*q[i]*5**(n-1))%M
                A.append(r)
        ref.A=A
        sys=ref.triangular([n]*len(A))
        if sys is None:continue
        R,piv=sys
        need(len(piv)==3)
        x=[0,0,0]
        for idx in (2,1,0):
            col=piv[idx]
            r=R[idx]
            x[col]=(r[3]-sum(t*v for t,v in zip(r,x)))//r[col]%(M//r[col])
        need(all((sum(s*t for s,t in zip(v,x))-v[3])%M==0 for v in A))
        if not count:origin=x
        basis.append([t-z for t,z in zip(x,origin)])
        basis.extend(ref.kernel(R,piv));count+=1
    if not count:return 0,None
    out=[]
    for f in (lambda x:x[0],lambda x:x[1],lambda x:x[2],lambda x:x[1]+x[2]):
        t=min([n]+[order(f(x)) for x in basis])
        out.append((t,f(origin)%5**t))
    return count,out

for C in (EX1,EX2):
    for b in (1,2,3,4):
        n,R=reference(C,b)
        need(R==analyze(C,b)[1],C,b,R)
        print('h',max(i for i,t in enumerate(shape(C)[:-1]) if t),'beta',b,'passing words',n,'digits',R)
print('PASS')
