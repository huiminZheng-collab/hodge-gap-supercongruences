"""Full first-correction test at weights 12 to 15, at positive W."""
from filters import *
from collections import Counter

def main():
 for a in (12,13,14,15):
  accepted=set()
  modes=Counter()
  prec=Counter()
  candidates=0
  for vec,h,items in profiles(a):
   candidates+=len(items)
   for S in systems(a,h):
    for C,b,n,(x,y,z) in trial(a,S,terms(vec),items):
     accepted.add(C)
     X=x+sum(sizes(m)[0] for m in C)
     W=y+z+sum(sizes(m)[1] for m in C)
     require(X>0 and W>0)
     q=5**min(v(X),v(W))
     require(q<n and q>a and X%q==0 and (X//q)%5 and W>=2*q)
     modes[(q,1 if b!=4 else 2)]+=1
     prec[n]+=1
  print('weight',a,'after support',candidates,'joint cores',len(accepted),'phase systems',sum(modes.values()),'block',sorted(modes.items()),'precision',sorted(prec.items()))
  require((candidates,len(accepted),sum(modes.values()))=={12:(4309,130,130),13:(56369,2,13),14:(5273,0,0),15:(227596,0,0)}[a])
if __name__=='__main__':
 main()
