"""Exact three-row test on two active shifts. Standard library."""
from itertools import combinations
from fractions import Fraction as Q
from math import gcd,lcm
from twist import evaluate,need
def forms(p):
 from math import gcd
 H,K=[0],[0]
 for r in range(1,p):
  t=pow(r,-1,p)
  H.append((H[-1]+t)%p);K.append((K[-1]+pow(t,3,p))%p)
 L=[]
 for m in range(2,p):
  V=[i*pow(m,-1,p)%p for i in range(1,m) if gcd(m,i)==1]
  w=-sum(H[r-1] for r in V)
  d=sum(K[r-1] for r in V)
  a=2*w-sum(pow(r,-1,p)-1 for r in V)
  b=sum(pow(r,-2,p)-1 for r in V)*pow(2,-1,p)
  L.append((a%p,b%p,w%p,d%p))
 return list(zip(*L))

def det(rows):
 if not rows:return 1
 return sum((-1)**j*x*det([t[:j]+t[j+1:] for t in rows[1:]]) for j,x in enumerate(rows[0]))
def linear(z,x):return sum(a*b for a,b in zip(z,x))
def raw(m):
 return m*sum(Q(1,j) for j in range(1,m))-m+1,m**2*sum(Q(1,j*j) for j in range(1,m))-m+1,Q(m**3-m)
def canc(a,b):
 t=tuple(x-b*y-a*z for x,y,z in zip(raw(a*b),raw(a),raw(b)))
 den=lcm(*[x.denominator for x in t])
 return [int(x*den) for x in t]

def ranks():
 S=[canc(a,b) for a,b in ((2,2),(2,3),(2,4),(3,3))]
 g=gcd(*(det(T) for T in combinations(S,3)))
 need(g==180)
 print('scaled rows',S,'gcd',g)
 for p in (7,11,13,17,19,23,29,31,37,41,43,47):
  A,B,W,D=forms(p)
  table=[A,B,W] if p==7 else [A,B,W,D]
  for J in combinations(range(p-2),len(table)):
   d=det([[r[j] for j in J] for r in table])%p
   if d:break
  need(d)
  print('prime',p,'pivot orbits',tuple(j+2 for j in J),'minor',d)

def f(p,x,N=3):
 # The added factor kills b>=2, and does not change b=0,1 to precision N.
 O=[(i+2,p*(p-1)*y+((p-1)*p**N if i==p-3 else 0)) for i,y in enumerate(x)]
 D,s,W,F=evaluate(p,3,N,O)
 need(s==(0,1,2))
 a,b,c=F[1][0],F[2][0],F[2][1]
 need(a%p==b%p==c%p==0)
 need((2*c-2*a-b)%(p*p)==0)
 return a//p,b//p,c//p,((2*c-2*a-b)//(p*p))%p**(N-2)

def grid(p):
 A,B,W,D=forms(p)
 N=p-2
 E=[tuple(int(i==j) for j in range(N)) for i in range(N)]
 pts=[(0,)*N]+E+[tuple(a+b for a,b in zip(e,g)) for i,e in enumerate(E) for g in E[i:]]
 for x in pts:
  a,b,c,r=f(p,x)
  need((a-linear(A,x))%p==0,(p,x,'A'))
  need((b-linear(B,x))%p==0,(p,x,'B'))
  need((r-linear(D,x)+linear(W,x)**2)%p==0,(p,x,r,'R'))
 print('Newton grid',p,len(pts),'PASS')
 if p==13:
  print('rows',A,B,W,D)
  # Check analytic derivatives after one digit at points with mixed entries.
  for t in (1,2,11):
   x=[(i*i+t*i+2*t)%p for i in range(N)]
   U=f(p,x,4)
   for j in range(4):
    x[j]+=p
    V=f(p,x,4)
    x[j]-=p
    need(all((b-a-p*k)%p**2==0 for a,b,k in zip(U,V,[A[j],B[j],A[j]+7*B[j],D[j]-2*linear(W,x)*W[j]])))
  print('lift differences at 3 points PASS')

if __name__=='__main__':
 ranks()
 for p in (7,11,13,17):grid(p)
 print('PASS')
