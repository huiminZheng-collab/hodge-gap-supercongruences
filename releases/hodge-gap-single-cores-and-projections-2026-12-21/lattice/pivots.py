"""Rectangular rank and central support: prime-field tests independent of any geometry.
Use all digit shifts and all low columns. Matrix arithmetic in F_p.
"""
from itertools import combinations_with_replacement, combinations
from functools import cache
from math import gcd,comb
from collections import Counter

def test(x,*why):
 if not x:raise ArithmeticError(why)

def mul(a,b,n,p):
 z=[0]*n
 for i,x in enumerate(a[:n]):
  if x:
   for j,y in enumerate(b[:n-i]):z[i+j]+=x*y
 return tuple(t%p for t in z)

@cache
def unit(p,n,r,b):
 z=(1,)
 for i in range(1,r+1):
  t=pow(i,-1,p)
  z=mul(z,(1+b*t,t),n,p)
 return z

def low(p,res):
 d=len(res);g=(d-1)//2
 counts=Counter((r-1)%p for r in res)
 power=p
 while power<g:power*=p
 e=-d*pow(2,-1,power)%power
 out=tuple(0 if i%(p-1) else (-1)**(i//(p-1))*comb(e,i//(p-1))%p for i in range(g))
 U=[[0]*g for i in range(g)]
 for b in range(p):
  z=out
  for r,N in counts.items():
   t=unit(p,g,r,b)
   while N:
    if N&1:z=mul(t,z,g,p)
    N//=2
    if N:t=mul(t,t,g,p)
  if not any(z):continue
  for j in range(g):
   for i,t in enumerate(z):U[i][j]=(U[i][j]+t)%p
   z=tuple((v*b+u)%p for v,u in zip(z,(0,)+z))
 return U

def pivot(v,P,p):
 v=list(v)
 for i,u in P.items():
  x=v[i]
  if x:v=[(a-x*b)%p for a,b in zip(v,u)]
 k=next((i for i,x in enumerate(v) if x%p),None)
 if k is None:return False
 q=pow(v[k],-1,p)
 P[k]=[(x*q)%p for x in v]
 return True

def stats(p,d,U,extra=()):
 # a leading independent column interval and the projected kernel of Z
 g=len(U);D=d-2
 P={};bad=[];last=0;A={}
 for j,v in enumerate(zip(*U)):
  if not pivot(v,P,p):bad.append(j)
  if len(P)==j+1:
   A=P.copy()
   if max(P)==j:last=j+1
 rank=len(P)
 J=[i for i in range(g) if i not in A]
 if not J: return ('square',last,rank,())
 if d-2*last<=p:return ('leading',last,rank,tuple(J))
 if d-2*J[0]<=p:return ('rectangle',last,rank,tuple(J))
 def trouble(i,j):
  if i==j and d%2==0:return False
  u=D-i-j
  if u>p*(p-1)-3:return True
  if u%(p-1)==0 and i!=j and (i,j) not in extra:return True
  if (u+1)%(p-1)==0:
   if i-1 in bad or j-1 in bad:return True
   if d%2 and g-1 in bad and (g-i)%(p-1)==0 and (g-j)%(p-1)==0:return True
  return False
 allowed=[(i,j) for i in J for j in J if i<=j and trouble(i,j)]
 if not allowed:return ('support',last,rank,tuple(J))
 # project low columns along A onto coordinate rows J
 Q={}
 for v in P.values():
  v=list(v)
  for i,row in A.items():
   v=[(x-v[i]*y)%p for x,y in zip(v,row)]
  pivot(v,Q,p)
 eta=1 if d%2 else -1
 T={}
 for m,x in enumerate(Q.values()):
  for n,y in enumerate(Q.values()):
   if n<m or n==m and eta<0:continue
   pivot([(x[i]*y[j]+(eta*x[j]*y[i] if i!=j else 0))%p for i,j in allowed],T,p)
 if len(T)==len(allowed):return ('isotropy',last,rank,tuple(J))
 return ('open',last,rank,tuple(J))

def orbits(p,M):
 return [i*pow(m,-1,p)%p for m in M for i in range(1,m) if gcd(m,i)==1]

def census():
 # only symmetric residue patterns without 0 and 1
 for p in (5,7,11,13):
  h=(p-1)//2
  top={5:17,7:20,11:17,13:17}[p]
  T=Counter();count=0
  for d in range(p+1,top+1):
   for pairs in combinations_with_replacement(range(2,h+2),d//2):
    r=[z for a in pairs for z in (a,p+1-a)]+[h+1]*(d%2)
    U=low(p,r)
    if not U[0][0]:continue
    count+=1
    typ,k,rank,missing=stats(p,d,U)
    T[typ]+=1
    if d<=p+2:test(typ!='open',p,d,r)
  print('p',p,'orders',p+1,top,'ordinary',count,sorted(T.items()),flush=True)

def actual():
 for p in (7,13,23,29,31,37,47,53,61,71,79,101):
  if p%8 not in (5,7):continue
  res=orbits(p,[m for m in range(2,p) if (p-1)%m==0]+[2]*4)
  test(len(res)==p+2)
  U=low(p,res)
  typ,k,t,J=stats(p,p+2,U)
  test(U[0][0]==(1-pow(16,-1,p))%p and 0<t<len(U) and typ!='open',p,t,typ)
  print('rational family',p,'g',len(U),'rank',t,'last unit',k,'missing',J)
if __name__=='__main__':
 actual()
 census()
 print('PASS')
