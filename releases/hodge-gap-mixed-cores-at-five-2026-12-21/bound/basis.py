"""Use determinant-minimizing bases to audit the inhomogeneous high range.

No imports from either published or candidate arithmetic implementations.
"""
from full_shift import D, support, gcd
from itertools import combinations, product
from functools import cache
from collections import Counter
if not __debug__:raise ValueError('enable assertions')


def ord5(n):
    if not n:return 100
    e=0
    while n%5==0:e+=1;n//=5
    return e

@cache
def J(m,u):
    return m**u-sum(J(i,u) for i in range(1,m) if m%i==0)

@cache
def M(m):
    a=m**m
    for i in range(1,m):
        if m%i==0:a//=M(i)
    return a

@cache
def F(m,u):
    if u!=1:return J(m,u)-J(m,1)
    # Terms with odd j>=59 have j-1-v5(j) >= 24; j<=57 loses at most three digits.
    p=5**28
    v=M(m)**4%p
    y=(v-1)*pow(v+1,-1,p)%p
    return 2*sum(pow(y,j,p)//5**(ord5(j)+1)*pow(j//5**ord5(j),-1,p)
                 for j in range(1,58,2))%(5**24)

def det(A):
    if not A:return 1
    return sum((-1)**i*x*det([r[:i]+r[i+1:] for r in A[1:]]) for i,x in enumerate(A[0]))

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def matmul(x,M):
    return tuple(dot(x,z) for z in zip(*M))

def moments(a):
    return tuple(range(1,a,2))

def step(u):
    if u==1:return 1
    return u-ord5(u)-(1+ord5(u-1) if u%4==1 else 0)

def factor(u):
    if u==1:return 1
    s=u//5**ord5(u)
    if u%4==1:return -(s*((u-1)//5**ord5(u-1)))%5
    return 3*s%5

@cache
def systems(a,h):
    pref=(1,0)+(1-h%2,)*(h-1)
    S=set()
    for t in product((0,1),repeat=a-len(pref)):
        seq=pref+t
        S.add(tuple(max((a-j-step(u)+1 for j in range(a-u) if seq[j]!=seq[j+u]),default=0)
                 for u in moments(a)))
    R=[]
    for B in sorted(S,key=sum):
        if not any(all(x<=y for x,y in zip(X,B)) for X in R):R.append(B)
    for B in S:
        X=next(X for X in R if all(x<=y for x,y in zip(X,B)))
        for u,s,t in zip(moments(a),X,B):
            assert not s or s==t or a-step(u)+1-s+u>h
    return R


@cache
def basis(a,t):
    M=[tuple(F(m,u) for m in (2,3,4)) for u in moments(a)]
    M.extend([(1,0,0),(0,1,0),(0,0,1)])
    t=t+(0,0,0)
    _,keys,d,A=min((ord5(d)-sum(t[j] for j in k),k,d,A)
                 for k in combinations(range(len(M)),3)
                 if (A:=[M[j] for j in k]) and (d:=det(A)))
    e=ord5(d)
    adj=[tuple((-1)**(i+j)*det([r[:i]+r[i+1:] for r in A[:j]+A[j+1:]]) for j in range(3))
         for i in range(3)]
    digits=[min(t[j]+ord5(x) for x,j in zip(rr,keys))-e for rr in adj]
    assert min(digits)>=0
    tests=[]
    for i,r in enumerate(M):
        if i in keys:continue
        co=matmul(r,adj)
        assert all(ord5(z)>=e+t[i]-t[j] for j,z in zip(keys,co))
        vec=[0]*len(M)
        vec[i]=d
        for j,z in zip(keys,co):vec[j]=-z
        cutoff=5**(t[i]+e)
        if any(w%cutoff for w in vec):tests.append((vec,cutoff))
    @cache
    def contributions(m):
        return tuple(dot(row,[F(m,u) for u in moments(a)])%cut for row,cut in tests)
    def solve(cores,Q):
        rhs=[factor(u)*Q[a-step(u)+1-s+u]*5**(s-1) if s else 0 for u,s in zip(moments(a),t)]
        rhs.extend((0,0,0))
        ok=[tuple(z*dot(v,rhs)%cut for z in range(1,5)) for v,cut in tests]
        for C in cores:
            cols=tuple(map(contributions,C))
            bits=15
            for i,(vec,cut) in enumerate(tests):
                val=sum(w[i] for w in cols)%cut
                bits&=sum(1<<j for j,x in enumerate(ok[i]) if x==val)
                if not bits:break
            if not bits:continue
            for j in range(4):
                if not (bits>>j)&1:continue
                r=[(1+j)*x-sum(F(m,u) for m in C) for x,u in zip(rhs,moments(a))]
                r.extend((0,0,0))
                sol=[]
                for v,n in zip(adj,digits):
                    num=dot(v,[r[k] for k in keys])
                    assert num%5**e==0
                    sol.append(num//5**e*pow(d//5**e,-1,5**n)%5**n)
                yield C,j+1,min(digits),sol
    return solve

den=sorted((m for m,v in D.items() if sum(v)<=15),reverse=True)
@cache
def fill(f,j):
    if sum(f)==0:return ((),)
    out=[]
    for k,m in enumerate(den[j:],j):
        g=tuple(x-y for x,y in zip(f,D[m]))
        if min(g)>=0:
            out.extend((m,)+C for C in fill(g,k))
    return tuple(out)

@cache
def cnt(m):
    R=Counter(i*pow(m,-1,5)%5 for i in range(1,m) if gcd(m,i)==1)
    return R[3],R[4]

def audit(a):
    candidates=0
    unique=set()
    sections=Counter()
    for bars in combinations(range(a+4),4):
        f=tuple(r-l-1 for l,r in zip((-1,)+bars,bars+(a+4,)))
        h,Q=support(f)
        if h<0:continue
        work=[C for C in fill(f,0) if C[0]!=C[-1]]
        if not work:continue
        candidates+=len(work)
        for t in systems(a,h):
            for C,b,n,(x,y,z) in basis(a,t)(work,Q):
                unique.add(C)
                X=x+sum(cnt(m)[0] for m in C)
                W=y+z+sum(cnt(m)[1] for m in C)
                q=5**min(ord5(X),ord5(W))
                assert X>0 and a<q<5**n and X//q%5 and W>=2*q
                sections[q,1+int(b==4),n]+=1
    print(a,candidates,len(unique),sum(sections.values()),sorted(sections.items()),flush=True)
    assert (candidates,len(unique),sum(sections.values()))=={
        12:(4309,130,130),13:(56369,2,13),14:(5273,0,0),15:(227596,0,0)
    }[a]

if __name__=='__main__':
    for a in range(12,16):audit(a)
