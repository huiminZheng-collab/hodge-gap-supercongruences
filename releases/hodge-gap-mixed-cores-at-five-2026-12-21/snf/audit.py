"""Mixed-modulus audit. All arithmetic is exact, with no Smith reduction."""
from functools import cache
from math import gcd, prod, comb, factorial
from itertools import combinations
from heapq import heappop,heappush
from collections import Counter

INF = 10**6
N = 224
GEM = tuple(range(5,30,4))
MS = tuple(m for m in range(6,31) if m % 5)

def require(x,*args):
    if not x:
        raise ArithmeticError(args)

def v(x):
    if not x:
        return INF
    n=0
    while not x%5:
        x//=5
        n+=1
    return n

@cache
def divisors(m):
    return [s for s in range(1,m) if m%s==0]

@cache
def J(m,u):
    return m**u-sum(J(s,u) for s in divisors(m))

@cache
def M(m):
    t,r=divmod(m**m,prod(M(s) for s in divisors(m)))
    require(r==0)
    return t

@cache
def deletion(m):
    return sum(gcd(m,i)==1 for i in range(5,m,5))

@cache
def L(m,bits=N):
    require(m%5)
    # log(M^4)/5, modulo 5^bits, by a first difference at 5^bits.
    x=pow(M(m),4*5**bits,5**(2*bits+1))
    q,r=divmod(x-1,5**(bits+1))
    require(r==0)
    return q

@cache
def coeff(m,u):
    return J(m,u)-J(m,1) if u else L(m)

def cost(u):
    require(u>=3 and u%2)
    return u-1-v(u-1) if u%4==1 else u

@cache
def loss(u,w):
    if gcd(u,w)>1:
        return INF
    queue=[(0,0)]
    done=set()
    while queue:
        val,x=heappop(queue)
        if x==1:
            return val
        if x in done:
            continue
        done.add(x)
        for s in (u,w):
            for y in (x+s,x-s):
                if y>=0 and y not in done:
                    heappush(queue,(max(val,min(x,y)+cost(s)),y))
    raise AssertionError

def gem_branches(steps):
    return tuple(((0,1),)+tuple((w,loss(u,w)) for w in steps if gcd(u,w)==1)
                 for u in steps)

def dot(x,y):
    return sum(a*b for a,b in zip(x,y))

@cache
def determinant(rows,cols):
    if not rows:
        return 1
    return sum((-1)**i*coeff(cols[0],u)*determinant(rows[:i]+rows[i+1:],cols[1:])
               for i,u in enumerate(rows))

@cache
def rowbase(rows):
    return min(v(determinant(rows,cols)) for cols in combinations((2,3,4),len(rows)))

@cache
def rowaug(rows,pairs):
    return min(v(sum(k*determinant(rows,(m,)+cols) for m,k in pairs))
               for cols in combinations((2,3,4),len(rows)-1))

@cache
def base(branch):
    num=len(branch)
    tau=[0]+[INF]*3
    augmented=[]
    for size in range(1,min(4,num)+1):
        for chosen in combinations(branch,size):
            rows,weights=zip(*chosen)
            fee=sum(weights)
            if size<4:
                tau[size]=min(tau[size],fee+rowbase(rows))
            augmented.append((rows,fee))
    return tau,tuple(augmented)

@cache
def aug(branch,pairs):
    mu=[INF]*5
    for rows,fee in base(branch)[1]:
        if fee<mu[len(rows)]:
            mu[len(rows)]=min(mu[len(rows)],fee+rowaug(rows,pairs))
    return tuple(mu)

def test(branch,pairs,a,mult=1):
    # scaling all entries on the right by mult adds its 5-valuation.
    threshold=min(x-j*a for j,x in enumerate(base(branch)[0]))
    equality=min(x-j*a for j,x in enumerate(aug(branch,pairs)))
    return equality+v(mult)>=threshold

def all_phases(pairs,a,mult=1,steps=GEM):
    return all(any(test(b,pairs,a,mult) for b in gem_branches(steps[:j]))
               for j in range(3,len(steps)+1))

def sweep(criterion):
    hits={}
    for m in MS:
        w=deletion(m)
        require(2*w+(m>6)<=J(m,1))
        hits[m]=[a for a in range(10,209) if a%w==0 and criterion(((m,1),),a,a//w)]
    equal=[]
    for m,n in combinations(MS[:6],2):
        for k in range(1,121):
            a=k*(deletion(m)+deletion(n))
            if 31<=a<=120:
                equal.append(criterion(((m,1),(n,1)),a,k))
    mixed={(x,a-x) for a in range(25,51) for x in range(1,a)}
    survive=[(x,y) for x,y in sorted(mixed) if criterion(((6,x),(8,y)),x+y,1)]
    require(len(equal)==600 and len(mixed)==949)
    return hits,sum(equal),survive

def two_jet(x,y,z):
    # Factorial forms of the complete 2,3,4 orbits.
    mod=5**8
    def fun(j):
        U=factorial(2*j)//factorial(j)**2*pow(4,-j,mod)%mod
        V=factorial(3*j)//factorial(j)**3*pow(27,-j,mod)%mod
        W=factorial(4*j)//(factorial(2*j)*factorial(j)**2)*pow(64,-j,mod)%mod
        return pow(U,x,mod)*pow(V,y,mod)*pow(W,z,mod)%mod
    F=[fun(j) for j in range(50)]
    a,b,c,d=[sum(F[:m])%mod for m in (5,10,25,50)]
    return a%5,v((c-a*a)%mod),v((d*a-b*c)%mod)

def audit():
    require(all(L(m,N)%5**220==L(m,220) for m in (2,3,4)+MS))
    require(v(L(6))==2)
    low=[loss(u,w) for u,w in combinations(GEM,2) if gcd(u,w)==1]
    print("minimax",low)
    require(low==[9,15,19,20,29,17,17,31,35,25,31,25,38,33,33,43,41,47,49])
    b5=gem_branches(GEM)[0]
    s=base(b5)[0]
    diags=tuple(s[j]-s[j-1]-1 for j in range(1,4))
    print("branch 5 powers",diags)
    require(diags==(0,10,18))
    hits,nequal,survive=sweep(all_phases)
    for m in MS:
        print("m",m,"a_m",deletion(m),"pass",hits[m])
        require(max(hits[m])=={23:28,27:20}.get(m,30))
    require([len(hits[m]) for m in MS]==[13,21,13,13,11,13,7,21,7,4,13,4,7,11,5,13,4,3,7,5])
    require(nequal==0 and len(survive)==32 and (9,22) in survive)
    print("equal",nequal,"of 600")
    print("unequal",len(survive),"of 949",survive)
    for j in range(3,8):
        print("9,22 prefix",j,[GEM[t] for t,br in enumerate(gem_branches(GEM[:j])) if test(br,((6,9),(8,22)),31)])
    jets=[two_jet(*values) for values in ((20,20,60),(40,20,40),(20,40,40))]
    require(jets==[(2,4,5),(2,4,5),(2,3,4)])
    print("empty cores",jets)
    print("PASS")

if __name__=="__main__":
    audit()
