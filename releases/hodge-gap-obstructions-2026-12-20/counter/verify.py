"""Check full certificate for d=3..10. Invoke python -B verify.py > checked.txt"""
import csv
from collections import Counter
from math import gcd
from sieve import trace, cases, polynomial, irreducible, prime

def inventory():
    for d in range(4,11):
        for A in cases(d):
            for t in (-1,1):
                if d==4 and t==1:continue
                if A==(2,)*d and t==(-1)**d:continue
                yield d,A,t

def check():
    if not __debug__:raise RuntimeError("run without -O")
    trials=[trace(23,1,(2,h),-1) for h in (3,4,6)]
    assert trials==[13,-7,13]
    print("d=3 at 23, mixed upper parameters:",trials,file=__import__('sys').stderr)
    with open("witness.tsv",encoding="ascii") as fin:
        rows=csv.reader(fin,delimiter="\t")
        next(rows)
        records=[]
        for ds,As,ts,bs,ls in rows:
            records.append((int(ds),tuple(map(int,As.split(','))),int(ts),int(bs),int(ls)))
    assert [(d,A,t) for d,A,t,b,l in records]==list(inventory())
    counts=Counter()
    for d,A,t,b,l in records:
        assert prime(b) and prime(l) and l!=b and b%2 and all(gcd(m,b)==1 for m in A)
        z=polynomial(d,A,t,b)
        assert z
        T,eig,P,Q=z
        assert len(Q)>=3 and Q[-1]==1
        assert irreducible(Q,l)
        # no inverse pair may collapse at a central root
        assert Q!=[-4*b**(d-1),0,1]
        counts[d,t]+=1
        print((d,A,t,(b,l,T,eig,P,Q)))
    print("certificates",len(records),sorted(counts.items()),file=__import__('sys').stderr)
if __name__=='__main__':check()
