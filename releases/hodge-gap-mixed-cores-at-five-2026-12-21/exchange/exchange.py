"""Exact mixed-precision feasibility tests by choosing and exchanging rows.

This is a local experiment on a fixed hypergeometric core, not an implementation
of the dynamical Andre-Oort theorems. Only Python's standard library is used.
"""
from itertools import combinations
from math import prod,gcd,comb
from functools import cache
from collections import Counter

CORE=(6,6,6,8,9,12,12,13,16,17,18,18,19,24)

def need(b,*args):
    if not b: raise ArithmeticError(args)

def val(x,p=5):
    if x==0:return 10**6
    u=0
    while x%p==0:x//=p;u+=1
    return u

def det(A):
    if not A:return 1
    return sum((-1)**i*t*det([r[:i]+r[i+1:] for r in A[1:]]) for i,t in enumerate(A[0]) if t)

def solve(A,b,p,mod):
    # A is a list of row tuples over the ordinary integers.
    D=det(A)
    if not D:return None
    scale=p**val(D,p)
    Dinv=pow(D//scale,-1,mod)
    nums=[det([r[:i]+(t,)+r[i+1:] for r,t in zip(A,b)]) for i in range(len(A))]
    if any(t%scale for t in nums):return None
    x=tuple((t//scale)*Dinv%mod for t in nums)
    need(all((dot(r,x)-t)%mod==0 for r,t in zip(A,b)))
    return x

def dot(r,x):
    return sum(a*b for a,b in zip(r,x))

def directions(A,p):
    # Rows of cofactors are transposes of columns of the inverse up to scale.
    for i in range(len(A)):
        C=[(-1)**(i+j)*det([r[:j]+r[j+1:] for r in A[:i]+A[i+1:]]) for j in range(len(A))]
        g=p**min(val(t,p) for t in C)
        u=tuple(t//g for t in C)
        need(not all(t%p==0 for t in u))
        need(all((dot(r,u)!=0)==(i==s) for s,r in enumerate(A)))
        yield u

def factors(m):
    return [t for t in range(2,m+1) if m%t==0 and all(t%i for i in range(2,t))]

@cache
def moment(m,u,bits):
    P=factors(m)
    phi=sum(gcd(j,m)==1 for j in range(1,m))
    if u==1:
        M=m**phi*prod(t**(phi//(t-1)) for t in P)
        # Difference quotient for log(M^4)/5.
        s=5**bits
        r=pow(M,4*s,5*s*s)-1
        need(r%(5*s)==0)
        return r//(5*s)
    J=m**u
    for t in P:J=J//(t**u)*(t**u-1)
    return J-phi

def cost(u):
    return (u if u%4==3 else u-1-val(u-1))-val(u)

def deletion_poly(C):
    Q=[1]
    for m in C:
        for j in range(1,(m-1)//5+1):
            if gcd(j,m)==1:
                t=j*pow(m,-1,5)
                Q=[(x*t+y)%5 for x,y in zip(Q+[0],[0]+Q)]
    return Q

def test_case(C,bits,only_one=False):
    # The flat interior makes every length use just one affine form.
    Q=deletion_poly(C)
    a=len(Q)-1
    need(Q==[4]+[0]*(a-1)+[1],Q)
    need(a<=bits)
    U=tuple(range(1,a,2))
    mod=5**a
    keys=U+('x','y','z')
    rows={u:(tuple(moment(m,u,bits) for m in (2,3,4)),-sum(moment(m,u,bits) for m in C)) for u in U}
    for i,k in enumerate(keys[-3:]):rows[k]=(tuple(int(j==i) for j in range(3)),0)
    def profile(x):
        return tuple(min(a,val(dot(rows[u][0],x)-rows[u][1])) for u in U)
    def graph(prof):
        if prof[0]<a:return None
        adj=[1<<i for i in range(a)]
        for u,t in zip(U[1:],prof[1:]):
            # Failures occur at the first consecutive starts j with
            # t < a+1-cost(u)-j. Those endpoints must have equal labels.
            for j in range(min(a-u,max(0,a+1-cost(u)-t))):
                adj[j]|=1<<(j+u)
                adj[j+u]|=1<<j
        for i in range(a):
            for j in range(a):
                if adj[j]>>i&1:adj[j]|=adj[i]
        if adj[0]&2:return None
        return tuple(sorted(set(adj)))
    count=Counter()
    retained=[]
    for B in combinations(keys,3):
        count['bases']+=1
        A,b=map(list,zip(*(rows[k] for k in B)))
        x=solve(A,b,5,mod)
        if x is None:continue
        count['integral']+=1
        t=profile(x)
        if t[0]==a:count['log']+=1
        G=graph(t)
        if G is not None:
            count['pass']+=1
            retained.append((B,x,G,tuple(directions(A,5))))
    need(retained)
    x0=retained[0][1]
    def check_depth(h):
        s=5**(h-1)
        for B,x,G,V in retained:
            if any((t-u)%(5*s) for t,u in zip(x0,x)):
                return False,('center',x0,x)
            for u in V:
                y=tuple((t+s*b)%mod for t,b in zip(x,u))
                if graph(profile(y)) is not None:return False,('line',x,y)
        return True,None
    h=0
    for h1 in range(1,a+1):
        b,example=check_depth(h1)
        if not b:break
        h=h1
    print('a',a,'lift precision',bits,'label words',2**(a-2),'counts',dict(count))
    print('viable bases',[(B,len(G)) for B,x,G,V in retained][:15])
    print('exact common precision',h,tuple(t%5**h for t in x0))
    print('failure at next digit',example)
    if h<a:
        typ,w,z=example
        for t in (w,z):
            need(graph(profile(t)) is not None)
        need(any((l-r)%5**(h+1) for l,r in zip(w,z)))
    all_graphs={G for B,x,G,V in retained}
    print('graphs',len(all_graphs),list(all_graphs)[:3])
    print('first representative',x0,profile(x0))
    return h,tuple(t%5**h for t in x0),all_graphs

if __name__=='__main__':
    v1=test_case(CORE,20)
    v2=test_case(CORE,44)
    need(v1==v2)
