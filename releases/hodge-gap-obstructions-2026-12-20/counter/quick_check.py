"""Verify finite certificate structure independently, without gamma recomputation.
For the traces themselves run gauss_verify.py certificates.txt.
"""
from ast import literal_eval
from collections import Counter
from itertools import chain
from math import comb, gcd
from sieve import irreducible, prime

def enum(d):
    # Generate ordered divisors using the multiplicative totient convolution.
    phi=list(range(201))
    for i in range(2,201):
        if phi[i]==i:
            for j in range(i,201,i):phi[j]-=phi[j]//i
    P=[[] for _ in range(d+1)]
    P[0]=[()]
    for m in range(2,201):
        j=phi[m]
        for k in range(j,d+1):
            P[k]+= [a+(m,) for a in P[k-j]]
    return P[d]

def main():
    if not __debug__:raise RuntimeError("run without -O")
    expected={(d,D,t) for d in range(4,11) for D in enum(d) for t in (-1,1)
              if not (d==4 and t==1) and not (D==(2,)*d and t==(-1)**d)}
    n=0
    for s in open("certificates.txt",encoding="utf-8-sig"):
        d,D,t,(b,l,T,r,P,Q)=literal_eval(s)
        expected.remove((d,D,t))
        assert all(m%b for m in D) and prime(b) and prime(l) and b!=l
        W=b**(d-1)
        rank=d if t==-1 else d-2+d%2
        h=rank//2
        assert len(P)==rank+1 and len(Q)==h+1 and Q[-1]==P[0]==1
        assert len(T)==h+int((d%2==0 and t==1) or rank%2)
        assert irreducible(Q,l) and Q!=[-4*W,0,1]
        # Expand the pair polynomial, rather than solve for it.
        pairs=[0]*(2*h+1)
        for j,c in enumerate(Q):
            for u in range(j+1):pairs[h-j+2*u]+=c*comb(j,u)*W**u
        if len(T)==h:
            assert P==pairs and r==0
            if d%2:assert P[h]
            full=P
        else:
            assert r*r==b**(2*((d-1)//2))
            full=[x-r*y for x,y in zip(pairs+[0],[0]+pairs)]
            assert P==(full if rank%2 else pairs)
            # The other sign must violate reciprocity of the paired remainder.
            v=[1]
            for x in full[1:h+2]:v.append(x-r*v[-1])
            assert v[h+1]!=W*v[h-1]
        # Cross-check traces in the opposite direction using T P'(T)/P(T).
        for i in range(1,len(T)+1):
            assert i*full[i]+sum(T[j-1]*full[i-j] for j in range(1,i+1))==0
        n+=1
    assert n==1128 and not expected
    print(f"checked {n} pair polynomials, inventory, sign, reciprocity and trace identities")

if __name__=="__main__":main()
