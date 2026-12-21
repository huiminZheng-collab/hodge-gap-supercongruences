"""Arbitrary mixed cores. Secondary digit obstruction and the two singular rays."""
from filters import *
@cache
def Qt(C,mx=25):
 Q=[1]
 for m in C:
  for i in range(1,(m-1)//5+1):
   if gcd(m,i)==1:
    j=(i*pow(m,-1,mx))%mx
    Q=[(m1+j*n1)%mx for m1,n1 in zip([0]+Q,Q+[0])]
 return Q

def sumcounts(C):
 return tuple(sum(sizes(m)[i] for m in C) for i in (0,1))

def stronger(a,h,Q):
 # Q is lifted modulo 25, and the residue counts X,W are multiples of 5.
 if (Q[2]-5*a*Q[1])%25:return -1
 if h:
  if h%2==0 and Q[3]:return -1
  if h%2==1 and h>=5 and (Q[4]-5*a*Q[3])%25:return -1
  return h
 I=[i for i in range(3,a-1) if Q[i]]
 if len({i%2 for i in I})>1:return -1
 return max(I,default=0)

def obstruction(a,h,Q,word):
 if a!=8 or h!=4:return False
 j=1 if word[5] else 4
 return (Q[5]+5*(j-a)*Q[4])%25!=0

def raycheck(a,C,h,H,Q):
 xc,wc=sumcounts(C)
 mod=5**a
 m=mod//5
 ulist=[0]+list(range(3,a,2))
 b=4
 L3=coeff(3,0)-coeff(4,0)
 require(v(L3)==1)
 inv=pow(L3//5,-1,m)
 value={u:sum(coeff(t,u) for t in C) for u in ulist}
 for e in range(1,a+1):
  q=5**e
  for eps in (0,1):
   x=eps*q-xc;w=(2-eps)*q-wc
   if x<0 or w<0:continue
   r=(m*b*Q[1]-value[0]-x*coeff(2,0)-w*coeff(4,0))%mod
   if r%5:continue
   y=(r//5)*inv%m
   if y>w:continue
   require(e<a or w>=m-1)
   A={u:(value[u]+x*coeff(2,u)+y*coeff(3,u)+(w-y)*coeff(4,u))%mod for u in ulist}
   require((A[0]-m*b*Q[1])%mod==0)
   require(all((coeff(3,u)-coeff(4,u))%5==0 for u in ulist))
   for word in patterns(a,H):
    if obstruction(a,h,Q,word):continue
    ok=True
    for u in ulist[1:]:
     for j in range(a-u):
      if word[j]==word[j+u]:continue
      if (5**loss(u,j)*rowunit(u)*A[u]+m*b*Q[u+j])%mod:
       ok=False;break
     if not ok:break
    if ok:
     yield (C,e,eps,x,w,y,word)
     break

def run(a):
 A=Counter();B=Counter();hits=[]
 for vec,h,items in profiles(a):
  if a==6 and not h:continue
  A[h]+=len(items)
  for C in items:
   Q=Qt(C)
   require([v0%5 for v0 in Q]==terms(vec))
   H=stronger(a,h,Q)
   if H<0:continue
   require(a%5 not in (0,1) or H>=5, (a,C,h,H))
   B[H]+=1
   hits.extend(raycheck(a,C,h,H,Q))
 print('weight',a,'primary',sorted(A.items()),'secondary',sorted(B.items()),'left',len(hits),hits[:3],flush=True)
 return hits
if __name__=='__main__':
 for a in range(6,12):require(not run(a))
