"""Independent split at the entry covering the middle unit of weight."""
from itertools import combinations_with_replacement,product,combinations
from collections import defaultdict,Counter
from functools import cache
from math import gcd
from two_rows import *


@cache
def counts(m):
    z=[0]*5
    t=[0]*5
    for i in range(1,m):
        if gcd(i,m)==1:
            r=i*pow(m,-1,5)%5
            t[r]+=1
            if 5*i<m:
                z[r]+=1
    check(t[0]==t[1]==sum(z) and t[2]==t[4])
    return tuple(z),t[3],t[2]


def polynomial(z):
    Q=[1]
    for r,t in enumerate(z):
        for _ in range(t):
            Q=[(x+r*y)%5 for x,y in zip([0]+Q,Q+[0])]
    return Q


def good_profiles(a,cap=8):
    for bars in combinations(range(a+4),4):
        z=tuple(r-l-1 for l,r in zip((-1,)+bars,bars+(a+4,)))
        Q=polynomial(z)
        support=[i for i in range(2,a) if Q[i]]
        h=max(support,default=0)
        if h<=cap and Q[2]==0 and all((i+h)%2==0 for i in support):
            yield z,h


def corpus(a,cap=8):
    # Choose the element containing the ceil(a/2)-th unit of total weight.
    # The left and right lists have weight at most floor(a/2).
    middle=(a+1)//2
    items=[(m,weight(m),counts(m)[0]) for m in range(6,3600) if m%5 and weight(m)<=a]
    ends=defaultdict(list)
    def fill(j,t,left,z):
        ends[z].append(left)
        for i in range(j,len(items)):
            m,w,d=items[i]
            if t+w<=a//2:
                fill(i,t+w,left+(m,),tuple(x+y for x,y in zip(z,d)))
    fill(0,0,(),(0,)*5)
    for z,h in good_profiles(a,cap):
        cores=[]
        for m,w,d in items:
            rest=tuple(x-y for x,y in zip(z,d))
            if min(rest)<0:
                continue
            for u,front in ends.items():
                if not sum(u)<middle<=sum(u)+w:
                    continue
                rear=ends.get(tuple(x-y for x,y in zip(rest,u)))
                if rear:
                    for x in front:
                        if x and x[-1]>m:
                            continue
                        for y in rear:
                            if y and y[0]<m:
                                continue
                            core=x+(m,)+y
                            if core[0]<core[-1]:
                                cores.append(core)
        if cores:
            check(len(cores)==len(set(cores)))
            yield z,h,cores


def step(u):
    return (u if u%4==3 else u-1-v(u-1))-v(u)


@cache
def branches(a,h):
    prefix=(1,0)+(tuple([1-h%2]*(h-1)) if h else ())
    S=range(3,a,2)
    loss=set()
    for suffix in product((0,1),repeat=a-len(prefix)):
        word=prefix+suffix
        loss.add(tuple(next((j+step(u) for j in range(a-u) if word[j+u]!=word[j]),a) for u in S))
    result=[]
    for vector in sorted(loss,reverse=True):
        if not any(all(x<=y for x,y in zip(vector,r)) for r in result):
            result.append(vector)
    return [((0,1),)+tuple((u,s) for u,s in zip(S,b) if s<a) for b in result]


@cache
def minor_values(rows,cols,m):
    return det(rows,(m,)+cols)


@cache
def system(a,B):
    threshold=0
    tests=[]
    for r in range(1,min(4,len(B))+1):
        for R in combinations(B,r):
            rows=tuple(u for u,l in R)
            gain=sum(a-l for u,l in R)
            for cols in combinations(FREE,r):
                threshold=max(threshold,gain-v(det(rows,cols)))
            for cols in combinations(FREE,r-1):
                tests.append((gain,rows,cols))
    return [(n-threshold,rows,cols) for n,rows,cols in sorted(tests,reverse=True) if n>threshold]


def accepts(a,B,core):
    for n,rows,cols in system(a,B):
        if sum(minor_values(rows,cols,m) for m in core)%5**n:
            return False
    return True


@cache
def cramer_matrix(a,B):
    choices=[]
    for i in range(3):
        options=[]
        for R in combinations(B,3):
            rows=tuple(u for u,l in R)
            d=det(rows,FREE)
            if d==0:
                continue
            cols=FREE[:i]+FREE[i+1:]
            n=min(a-l+v(det(rows[:k]+rows[k+1:],cols))-v(d) for k,(u,l) in enumerate(R))
            options.append((n,d,rows))
        if not options or max(options)[0]<=0:
            return None
        choices.append(max(options))
    return choices


def reduced(a,B,core):
    choices=cramer_matrix(a,B)
    if not choices:
        return None
    vals=[]
    for i,(n,d,rows) in enumerate(choices):
        k=5**v(d)
        num=(-1)**(i+1)*sum(minor_values(rows,FREE[:i]+FREE[i+1:],m) for m in core)
        check(num%k==0)
        vals.append(num//k*pow(d//k,-1,5**n)%5**n)
    X=vals[0]+sum(counts(m)[1] for m in core)
    W=vals[1]+vals[2]+sum(counts(m)[2] for m in core)
    return X,W,min(n for n,d,r in choices)


def study(a,cap=8):
    stats=Counter()
    total=Counter()
    count=Counter()
    fails=[]
    kept=set()
    for z,h,cores in corpus(a,cap):
        stats[h]+=len(cores)
        for B in branches(a,h):
            for C in cores:
                if not accepts(a,B,C):
                    continue
                kept.add(C)
                total[h]+=1
                vals=reduced(a,B,C)
                if vals is None:
                    fails.append((C,h,B,None))
                    continue
                X,W,n=vals
                e=min(v(X),v(W),n)
                q=5**e
                s=2 if v(X)==e else 3
                count[h,n,q,s]+=1
                if e>=n or q<=a or W<s*q or W==s*q and X==0:
                    fails.append((C,h,B,vals))
    print("a",a,"cores",sorted(stats.items()),"pass",len(kept),sorted(total.items()))
    print("det",sorted(count.items()),"exceptions",len(fails))
    for t in fails[:10]:
        print(t)
    check(not fails)
    check((dict(stats),len(kept),sum(total.values()))=={
        13:({3:18},6,11),
        12:({8:4204},166,166)
    }[a])
    return fails


def main():
    for a in (13,12):
        study(a)
    print("PASS")


if __name__=='__main__':
    main()
