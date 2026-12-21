"""Independent audit of word SETS for all 8 inhomogeneous phase cases.
Usage: python -B audit_words.py.
"""
import sys
from pathlib import Path
from itertools import combinations, product
from math import gcd
from projection import EX1,EX2,solve,need,dot,data
from check_all import coeff, order

def center_words(C,beta):
    a,rows,edges=data(C,beta)
    out=set()
    for inds in combinations(rows,3):
        A,B=map(list,zip(*(rows[i] for i in inds)))
        v=solve(A,B,5,5**a)
        if v is None:continue
        S=[];possible=True
        for i,j,k,e in edges:
            if k is None or (dot(rows[k][0],v)-rows[k][1])%5**e:
                if {i,j}=={0,1}:possible=False;break
                S.append((i,j))
        if possible:
            for rest in product((0,1),repeat=a-2):
                w=(1,0)+rest
                if all(w[i]==w[j] for i,j in S):out.add(w)
    return out

def modular(rows,M):
    # Instead of triangular reduction, apply full Smith-type elimination
    # by row and column additions in each remaining rectangle.
    R=[list(r) for r in rows]
    while R:
        if len(R[0])==1:return all(r[-1]%M==0 for r in R)
        e,i,j=min((order(r[j]),i,j) for i,r in enumerate(R) for j in range(len(r)-1))
        if e>=13:return all(r[-1]%M==0 for r in R)
        row=R.pop(i);q=5**e
        if row[-1]%q:return False
        u=pow(row[j]//q,-1,M)
        for r in R:
            t=r[j]//q*u
            r[:]=[(a-b*t)%M for k,(a,b) in enumerate(zip(r,row)) if k!=j]
    return True

def reference(C,beta):
    a=13;M=5**a
    Q=[1]
    for m in C:
        for i in range(5,m,5):
            if gcd(i,m)>1:continue
            Q=[(x*(i//5)*pow(m,-1,5)+y)%5 for x,y in zip(Q+[0],[0]+Q)]
    R={}
    for i in range(1,a):
        for j in range(i):
            k=i-j
            if k%2==0:
                r=[0]*4
            else:
                if k==1:factor=-5**j
                elif k%4==3:
                    f=order(k)
                    factor=-2*pow(k//5**f,-1,M)*5**(j+k-f-1)
                else:
                    f=order(k*(k-1))
                    factor=pow((k*(k-1))//5**f,-1,M)*5**(j+k-f-2)
                r=[coeff(m,k)*factor%M for m in (2,3,4)]
                r.append(sum(coeff(m,k) for m in C)*factor%M)
            r[-1]=(r[-1]+5**(a-1)*beta*Q[i])%M
            R[i,j]=r
    out=set()
    # No prior prefix constraint imposed, even steps included.
    for rest in product((0,1),repeat=a-2):
        w=(1,0)+rest
        if modular([r for (i,j),r in R.items() if w[i]!=w[j]],M):
            out.add(w)
    return out

if __name__=='__main__':
    for k,C in enumerate((EX1,EX2),start=1):
        for b in range(1,5):
            U=reference(C,b)
            V=center_words(C,b)
            need(U==V,k,b,U,V)
            print('EX',k,'beta',b,'words',len(U),sorted(''.join(map(str,w)) for w in U))
    print('PASS')
