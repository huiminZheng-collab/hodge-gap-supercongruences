"""Mixed cores only. Complete necessary first-correction congruences.
Uses the proved cut formulas in the sibling anonymous release."""
from pathlib import Path
import sys
from functools import cache
from itertools import product
from math import gcd
from collections import Counter
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'snf'))
from cuts import v,coeff,list_weights,require,cost,determinant

M=sorted((a,m) for m,a,phi in list_weights(3600) if a<=15)
def qvec(m):
 c=[0]*5
 for i in range(1,(m-1)//5+1):
  if gcd(m,i)==1:c[(i*pow(m,-1,5))%5]+=1
 return tuple(c)
def vecadd(u,t):
 return tuple(a+b for a,b in zip(u,t))
zero=(0,)*5
from functools import lru_cache
@lru_cache(None)
def terms(u):
 q=[1]
 for j,x in enumerate(u):
  for _ in range(x):
   q=[(m+j*n)%5 for m,n in zip([0]+q,q+[0])]
 return q
def good(u):
 q=terms(u)
 I=[i for i,t in enumerate(q) if 2<=i<len(q)-1 and t]
 if 2 in I or len({i%2 for i in I})>1: return -1
 return max(I,default=0)

# Sign convention for qvec: factors T+j. Recover the free and paired counts.
@cache
def sizes(m):
 r=Counter(i*pow(m,-1,5)%5 for i in range(1,m) if gcd(i,m)==1)
 require(r[0]==r[1] and r[4]==r[2] and r[0]==sum(qvec(m)))
 return (r[3],r[4])

def parts(n,slots=5):
 if slots==1: yield (n,);return
 for i in range(n+1):
  for t in parts(n-i,slots-1):yield (i,)+t

# All nondecreasing multisets with this exact vector.
den=[m for a,m in M]
V=[qvec(m) for m in den]
@lru_cache(40000)
def cores(q,b):
 a=sum(q)
 if not a:return ((),)
 out=[]
 for i in range(b,len(M)):
  if M[i][0]>a:break
  r=tuple(x-y for x,y in zip(q,V[i]))
  if min(r)>=0:
   out.extend((den[i],)+z for z in cores(r,i))
 return tuple(out)

def rowunit(u):
 if u%4==1:
  return pow((u//5**v(u))*((u-1)//5**v(u-1)),-1,5)
 return -2*pow(u//5**v(u),-1,5)%5

def patterns(a,h):
 p=(1,0)+((1-h%2,)*(h-1) if h else ())
 return (p+b for b in product(range(2),repeat=a-len(p)))

# Keep only systems not superseded by a weaker one on the same Q profile.
@cache
def systems(a,h):
 S=set()
 for word in patterns(a,h):
  k=tuple(next((j for j in range(a-u) if word[j]!=word[j+u]),a)
          for u in range(3,a,2))
  S.add(k)
 W=[]
 for k in sorted(S,key=sum,reverse=True):
  if not any(all(x>=y for x,y in zip(o,k)) for o in W):W.append(k)
 return tuple(((0,0),)+tuple((u,j) for u,j in zip(range(3,a,2),k) if j<a) for k in W)

def loss(u,j):
 return j+cost(u)-v(u)-1 if u else 0

def data(S,Q):
 return [Q[1] if not u else (-Q[u+j]*pow(rowunit(u),-1,5))%5 for u,j in S]

def form(R,y):
 return sum(a*b for a,b in zip(R,y))

# Modular elimination. Row operations on the augmented rows, pivot over
# the free columns. Return the transformation, pivot indices, and pivots.
@cache
def transform(a,S):
 n=len(S); mod=5**a
 A=[[5**loss(u,j)*coeff(m,u)%mod for m in (2,3,4)] + [int(l==i) for l in range(n)] for i,(u,j) in enumerate(S)]
 rem={0,1,2}
 pivots=[]
 for i in range(min(n,3)):
  t,r,c=min((v(A[l][k]),l,k) for l in range(i,n) for k in rem)
  if t>=a:break
  rem.remove(c)
  A[i],A[r]=A[r],A[i]
  p=5**t
  inv=pow(A[i][c]//p,-1,mod)
  B=A[i]=[x*inv%mod for x in A[i]]
  for r in range(i+1,n):
   q=A[r][c]//p
   A[r]=[(x-q*y)%mod for x,y in zip(A[r],B)]
   require(A[r][c]==0)
  pivots.append((c,p))
 require(all(not any(x[:3]) for x in A[len(pivots):]))
 d=[p for c,p in pivots]+[mod]*(n-len(pivots))
 return A,pivots,d

def trial(a,S,Q,items):
 mod=5**a
 A,piv,d=transform(a,S)
 F=[r[3:] for r in A]
 targ=[form(R,data(S,Q))%5 for R in F]
 # First solve the weaker divisibilities in each row.
 req=[(i,min(g,mod//5)) for i,g in enumerate(d) if g>1]
 req.sort(key=lambda t:-t[1])
 mul=[5**loss(u,j) for u,j in S]
 @cache
 def col(m):
  xs=[coeff(m,u)*f%mod for (u,j),f in zip(S,mul)]
  return tuple(form(R,xs)%mod for R in F)
 for C in items:
  Z=[col(m) for m in C]
  if any(sum(t[i] for t in Z)%g for i,g in req):continue
  b=[sum(t[i] for t in Z)%mod for i in range(len(S))]
  for beta in range(1,5):
   y=[(e*beta*(mod//5)-r)%mod for e,r in zip(targ,b)]
   if any(r%g for r,g in zip(y,d)):continue
   # Conservative common precision guaranteed by back substitution.
   x=[0,0,0];n=mod
   if len(piv)<3:n=1
   for i in range(len(piv)-1,-1,-1):
    c,p=piv[i]
    r=y[i]-form(A[i][:3],x)
    require(r%p==0)
    x[c]=r//p%(mod//p)
    n=min(n,mod//p)
   require(all((form(row[:3],x)-z)%mod==0 for row,z in zip(A,y)))
   yield C,beta,n,tuple(z%n for z in x)

def profiles(a,lo=0,hi=100):
 for q in parts(a):
  h=good(q)
  if h<lo or h>hi:continue
  items=[C for C in cores(q,0) if C[0]!=C[-1]]
  if items:yield q,h,items
