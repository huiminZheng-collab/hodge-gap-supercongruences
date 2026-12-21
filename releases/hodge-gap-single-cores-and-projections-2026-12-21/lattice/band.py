"""Arbitrary-width support via two logarithmic derivatives. Standard library."""
from pivots import low,orbits,test,pivot
from math import gcd
from collections import Counter
from itertools import combinations_with_replacement

def allowed(p,d,i,j,bad):
    # p>=5, actual idempotent. Diagonal multipliers are allowed to differ.
    D=d-2; r=D-i-j; n=p-1
    if i==j:
        return bool(d%2 and i-1 in bad and i not in bad and (r+1)%n==0)
    if r%n==0:return True
    w=1;q=1
    while q*n<=r+w:
        if (r+w)%(q*n)==0:
            for a in range(w+1):
                b=w-a
                if (D-2*i+2*a)%q or (D-2*j+2*b)%q:continue
                if w==1:
                    # An extra shift of a diagonal multiplier costs one digit.
                    if (D-2*i+2*a)%(q*p)==0 and (D-2*j+2*b)%(q*p)==0:return True
                    if a and i-1 in bad and i not in bad:return True
                    if b and j-1 in bad and j not in bad:return True
                else:return True
        q*=p;w+=1
    return False

def testrows(p,d,Q):
    g=len(Q)
    cols=list(zip(*Q)); A={};bad=set()
    for j,u in enumerate(cols):
        if not pivot(u,A,p):bad.add(j)
    if not bad:return ('square',g,0,0,0,0)
    t=min(bad);rho=len(bad)
    # Represent all Z by variables on unordered admissible pairs.
    eta=1 if d%2 else -1
    pairs=[(i,j) for i in range(g) for j in range(i,g) if allowed(p,d,i,j,bad)]
    s=len(pairs);M=[[] for i in range(g)]
    for k,(i,j) in enumerate(pairs):
        M[i].append((k,j,1))
        if i!=j:M[j].append((k,i,eta))
    def outcome(word):return word,t,rho,s,len(H),s-len(H)
    H={}
    if not s:return outcome('support')
    # Exact linear equations ZA=0. Use sparse elimination.
    def reduce(row):
        while row:
            i=min(row)
            if i not in H:
                b=pow(row[i],-1,p)
                H[i]={j:a*b%p for j,a in row.items()}
                return
            b=row[i]
            for j,a in H[i].items():
                c=(row.get(j,0)-a*b)%p
                if c:row[j]=c
                elif j in row:del row[j]
    for row in M:
        for v in cols[:t]:
            reduce({k:c*v[j]%p for k,j,c in row if v[j]})
    if len(H)==s:return outcome('prefix')
    tails=[v for i,v in enumerate(cols) if i>=t and i not in bad]
    for m,x in enumerate(tails):
        for y in tails[m+(eta<0):]:
            u={}
            for k,(i,j) in enumerate(pairs):
                h=(x[i]*y[j]+(eta*x[j]*y[i] if i!=j else 0))%p
                if h:u[k]=h
            reduce(u)
            if len(H)==s:return outcome('isotropy')
    return outcome('open')

def family(p,d,m=3):
    e=sum(gcd(k,m)==1 for k in range(1,m))
    return orbits(p,[m]+[2]*(d-e))

if __name__=='__main__':
    for p,d,m in [(5,32,3),(7,58,4),(7,63,3),(7,65,3),
                  (11,134,3),(13,184,3),(17,308,3),
                  (11,145,3),(13,197,4),(17,325,3)]:
        Q=low(p,family(p,d,m))
        print(p,d,m,testrows(p,d,Q),flush=True)
    print('PASS')
