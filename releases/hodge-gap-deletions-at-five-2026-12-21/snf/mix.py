from cuts import *
from math import lcm

@cache
def cofactor(U):
    c=[(-1)**i*determinant(U[:i]+U[i+1:],(2,3,4)) for i in range(4)]
    d=gcd(*c)
    require(d>0 and c[-1]!=0)
    if c[-1]<0:
        d=-d
    c=[a//d for a in c]
    h=[0]*(U[-1]//2+1)
    h[0]=-sum(c)
    for i,u in enumerate(U):
        h[u//2]=c[i]
    for t in (1,4,9,16):
        q=[0]*(len(h)-1)
        for i in range(len(h)-1,0,-1):
            q[i-1]=h[i]
            h[i-1]+=h[i]*t
        require(h[0]==0)
        h=q
    require(min(h)>=0 and max(h)>0)
    return tuple(c)

def candidates(B):
    for subset in combinations(B[1:],4):
        U,W=zip(*subset)
        yield U,max(x-v(y) for x,y in zip(W,cofactor(U)))

@cache
def costs():
    return list_weights()

@cache
def knapsack(U):
    base=[0]*209
    for m,a,phi in costs():
        D=sum(c*coeff(m,u) for c,u in zip(cofactor(U),U))
        require(D>0)
        base[a]=max(base[a],D)
    for i in range(2,209):
        base[i]=max(base[i],max(base[j]+base[i-j] for j in range(1,i//2+1)))
    return base

@cache
def last(U,loss):
    return max(t for t,z in enumerate(knapsack(U)) if t<=loss or z>=5**(t-loss))

def explore(H=20,n=19):
    S=tuple(range(3,n+1,2))
    branches=cuts(S,H)
    print("branches",len(branches),"sizes",Counter(len(b)-1 for b in branches),flush=True)
    data=[]
    for b in branches:
        if len(b)<5:
            continue
        t,U,L=min((last(U,V),U,V) for U,V in candidates(b))
        data.append((t,U,L,b))
    print('top',sorted(data,reverse=True)[:5])
    print('distribution',Counter(t for t,U,L,b in data))
    print('distinct sets',len(set(U for t,U,L,b in data)))
    print('all_sets',knapsack.cache_info())

if __name__=='__main__':
    explore()
