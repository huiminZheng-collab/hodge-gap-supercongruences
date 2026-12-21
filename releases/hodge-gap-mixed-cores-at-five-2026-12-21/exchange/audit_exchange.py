"""Stress test with exhaustive points, label words, and additive spans.
Usage: python -B audit_exchange.py.
"""
from itertools import product, combinations
from pathlib import Path
from random import Random
from collections import Counter
import sys
from exchange import need, dot, val, solve, directions

def span(generators,d,N):
    result={(0,)*d}
    for g in generators:
        if g not in result:
            result={tuple((x+t*y)%N for x,y in zip(r,g)) for r in result for t in range(N)}
    return result

def sample(p,M,d,n,h):
    N=p**M
    coeff=lambda: rng.randrange(-2*N,2*N+1)*p**rng.choice([0,0,0,1,2])
    rows=[]
    for i in range(n):
        r=tuple(coeff() for _ in range(d));b=coeff()
        if i and rng.randrange(4)==0:r=rng.choice(rows)[0]
        if not rng.randrange(7):r=(0,)*d
        rows.append((r,b))
    edges=[(rng.randrange(h),rng.randrange(h),rng.randrange(n+1),rng.randrange(M+1)) for _ in range(rng.randrange(1,20))]
    # row index n means unconditional equality
    def words(x):
        pairs=[(i,j) for i,j,k,e in edges if k==n or (dot(rows[k][0],x)-rows[k][1])%p**e]
        return {w for w in product((0,1),repeat=h-2) if all((1,0,*w)[i]==(1,0,*w)[j] for i,j in pairs)}
    allpoints={x:W for x in product(range(N),repeat=d) if (W:=words(x))}
    ref=set().union(*allpoints.values())
    R=rows+[(tuple(int(i==j) for i in range(d)),0) for j in range(d)]
    # Independent threshold via all-pairs max-min paths.
    def threshold(x,v):
        C=[[0]*h for _ in range(h)]
        for i,j,k,e in edges:
            b=M if k==n or (dot(rows[k][0],x)-rows[k][1])%p**e else e-val(dot(rows[k][0],v),p)
            C[i][j]=C[j][i]=max(C[i][j],b)
        for k,i,j in product(range(h),repeat=3):
            C[i][j]=max(C[i][j],min(C[i][k],C[k][j]))
        return C[0][1]
    closures=set();gen=[];base=None
    for B in combinations(R,d):
        A,b=map(list,zip(*B))
        x=solve(A,b,p,N)
        if x not in allpoints:continue
        closures.update(allpoints[x])
        if base is None:base=x
        gen.append(tuple((i-j)%N for i,j in zip(x,base)))
        for v in directions(A,p):
            s=threshold(x,v)
            y=lambda j:tuple((a+p**j*b)%N for a,b in zip(x,v))
            need(s==next(j for j in range(M+1) if allpoints[x]&allpoints.get(y(j),set())))
            gen.append(tuple(p**s*a%N for a in v))
            stats['direction checks']+=1
    need(ref==closures)
    if allpoints:
        diffs=[tuple((i-j)%N for i,j in zip(x,base)) for x in allpoints]
        need(span(gen,d,N)==span(diffs,d,N))
        stats['solvable']+=1
    stats['tested']+=1
    stats['points']+=N**d

if __name__=='__main__':
    rng=Random(192131)
    stats=Counter()
    for p in [2,3,5,7]:
        for _ in range(500):
            M,d=rng.choice([(M,d) for M in range(1,5) for d in (1,2,3) if p**(M*d)<=350])
            sample(p,M,d,rng.randrange(1,7),rng.randrange(2,7))
        print('p <=',p,dict(stats))
    print('PASS')
