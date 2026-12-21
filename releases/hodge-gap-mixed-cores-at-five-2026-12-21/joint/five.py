"""Deletion weight five, at least two distinct higher orbits."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'small'))
from lower import sumcounts,Qt,profiles,M,good,qvec,require
from sieve import check,units
from scan import filter_large
from collections import Counter
from itertools import product
import numpy as np

def allmixed(a,b=0):
 if not a:
  yield ();return
 for i in range(b,len(M)):
  t,m=M[i]
  if t>a:break
  for C in allmixed(a-t,i):yield (m,)+C

def phase():
 # Use the sample (6,6,6,6,12) so effective X=x+2 and W=w.
 C=(6,)*4+(12,)
 require(sumcounts(C)==(2,0))
 H=[]
 for X in range(25):
  for N in range(100):
   if (3*X-2*N)%5:continue
   x=(X-2)%25
   w=100+(N-x-2)%100
   H.append((X,N,x,w))
 require(len(H)==500)
 for n in (7,15,20,21,25):
  H=[z for z in H if not check(5,n,C,z[2],0,z[3])]
  print('phase',n,len(H),sorted(set((x%5,n0%20) for x,n0,_,_ in H)),flush=True)
  if n==7:require(all(X%5==0 for X,N,x,w in H))
 require(all(X%5==0 and N%20==10 for X,N,x,w in H))
 print('remaining',[(x,n) for x,n,_,_ in H])

def large(C,p):
 t,s=sumcounts(C)
 a,u=(-t)%5,(10-t-s)%20
 if p==11:
  pool=np.array([(x,y+110*(z<10),z) for x in range(a,110,5)
                 for z in range(120) for y in range((u-x-z)%10,110,10)],dtype=np.int64)
  return filter_large(11,C,pool,220,3)
 require(p==13)
 counts=np.zeros(5,dtype=np.int64);left=[]
 for base in range(0,156,6):
  pool=np.array([(x,y+156*(z<10),z) for x in range(base,base+6)
                 for z in range(166) for y in range((u-x-z)%4,156,4)],dtype=np.int64)
  c,b=filter_large(13,C,pool,312,4)
  counts[:len(c)]+=c
  left.extend(b)
 return counts.tolist(),left

def short(C,p,boundary):
 t,s=sumcounts(C)
 limit=110 if p==11 else 780
 require(p in (11,13) and all(m%p for m in C))
 trials=0;left=[]
 for w in range(21):
  if (s+w<2)!=boundary:continue
  for x in range((2*(w+s)-t)%5,10+limit,5):
   for y in range(w+1):
    trials+=1
    if not check(p,10,C,x,y,w-y):left.append((x,y,w-y))
 return trials,left

def main():
 phase()
 F=[C for C in allmixed(5) if C[0]!=C[-1]]
 require(len(F)==1978)
 cnt=Counter();keys=[];bad=[]
 for C in F:
  t,s=sumcounts(C)
  if s<2:
   c,e=short(C,11,True)
   cnt['edge']+=c
   require(not e,(C,e))
  V=tuple(map(sum,zip(*[qvec(m) for m in C])))
  h=good(V)
  if h<0:continue
  cnt['first']+=1
  Q=Qt(C)
  if Q[2]:continue
  cnt['next']+=1
  if h==4 and Q[3]:continue
  p=11 if all(m%11 for m in C) else 13
  require(all(m%p for m in C))
  cnt[p]+=1
  keys.append((p,C))
 print('counts',cnt,'boundary',bad[:3],flush=True)
 for p,C in sorted(keys):
  c,e=short(C,p,False)
  r,l=large(C,p)
  cnt['small'+str(p)]+=c
  cnt['large'+str(p)]+=r[0]
  print(p,C,c,r,len(e),len(l),flush=True)
  require(not e,(C,e))
  if l:bad.append((C,l))
 print(cnt,'left at auxiliary primes',bad)
 require(bad==[((9,14,14,24,24),[(14,12,89),(69,67,89)]),
               ((14,24,24,24,24),[(47,17,28),(102,72,28)])])
 for C,rows in bad:
  Q=Qt(C)
  require(Q==[9,15,0,20,5,1])
  print('incompatible cubic orders',C,Q,6,5)
 print('PASS')
if __name__=='__main__':main()
