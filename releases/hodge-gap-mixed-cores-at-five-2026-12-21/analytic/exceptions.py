"""Exact checks of the first-correction argument and the short support cases."""
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, combinations_with_replacement
from math import gcd, prod


def check(x,*args):
    if not x:
        raise AssertionError(args)


def val(n):
    if not n:
        return 999
    j = 0
    while n%5 == 0:
        n //= 5
        j += 1
    return j


def orbit(m):
    return tuple(j for j in range(1,m) if gcd(j,m)==1)


def inventory():
    d = {}
    for m in range(6,3600):
        if m%5:
            xs = [j for j in range(1,(m-1)//5+1) if gcd(j,m)==1]
            if len(xs)<=35:
                h = Counter((j*pow(m,-1,5))%5 for j in xs)
                d[m] = tuple(h[i] for i in range(5))
    absent = [m for m in d if all((j*pow(m,-1,5))%5 != 4 for j in orbit(m))]
    check(len(d)==255 and absent==[6,12])
    return d


def support(f):
    q = [1]
    for i,n in enumerate(f):
        for _ in range(n):
            q = [(y+i*x)%5 for x,y in zip(q+[0],[0]+q)]
    return [j for j in range(2,sum(f)) if q[j]]


def sparse():
    # If a>13 and h<=8, the polynomial TQ' - aQ is identically 0.
    for a in range(16,36):
        n=a//5
        for shape in combinations_with_replacement(range(5),n):
            k=Counter(shape)
            if k[0]==n:
                continue
            f=tuple(5*k[j]+(a%5 if j==0 else 0) for j in range(5))
            js=support(f)
            if all(j!=2 and j<=8 and j%2==js[-1]%2 for j in js):
                yield f, max(js,default=0)


def det(m):
    if not m:
        return 1
    return sum((-1)**i*x*det([r[:i]+r[i+1:] for r in m[1:]])
               for i,x in enumerate(m[0]))


@cache
def factors(m):
    out=[]
    i=2
    while m>1:
        if m%i==0:
            out.append(i)
            while m%i==0:
                m//=i
        i+=1
    return out


@cache
def entry(m,u):
    phi = m
    for p in factors(m):
        phi = phi//p*(p-1)
    if u==1:
        M=m**phi*prod(p**(phi//(p-1)) for p in factors(m))
        N=45
        value,r=divmod(pow(M,4*5**N,5**(2*N+1))-1,5**(N+1))
        check(not r)
        return value
    J=m**u
    for p in factors(m):
        J=J//(p**u)*(p**u-1)
    return J-phi


STEPS=tuple(range(1,16,2))
ROWS=tuple(combinations(STEPS,4))
D=inventory()


@cache
def cofactors(U):
    mat=[[entry(m,u) for m in (2,3,4)] for u in U]
    return tuple((-1)**j*det(mat[:j]+mat[j+1:]) for j in range(4))


@cache
def raw(U,m):
    return sum(z*entry(m,u) for z,u in zip(cofactors(U),U))


@cache
def common(U):
    return min(val(raw(U,m)) for m in D)


@cache
def form(U,m):
    return raw(U,m)//(5**common(U))


@cache
def extra(U):
    return tuple(common(U)-val(z) for z in cofactors(U))


@cache
def cost(u):
    if u==1:
        return 1
    return (u if u%4==3 else u-1-val(u-1))-val(u)


def cap(mask):
    b={}
    for u in STEPS:
        delta=(mask^(mask>>u))&((1<<(16-u))-1)
        if delta:
            b[u]=cost(u)+(delta&-delta).bit_length()-1
    return b


@cache
def maximal(h):
    if h==0:
        start,inc=1,4
    else:
        inc=1<<(h+1)
        start=1 if h%2 else inc-3
    masks=range(start,1<<16,inc)
    losses={tuple(b.get(u,999) for u in STEPS) for b in map(cap,masks)}
    worst=[]
    for x in sorted(losses,reverse=True):
        if not any(all(s<=t for s,t in zip(x,w)) for w in worst):
            worst.append(x)
    return tuple(worst)


@cache
def inequalities(h):
    out=[]
    for vec in maximal(h):
        b=dict(zip(STEPS,vec))
        rows=[]
        for U in ROWS:
            q=max(b[u]+e for u,e in zip(U,extra(U)))
            if q<35:
                rows.append((q,U))
        out.append(tuple(sorted(rows)))
    return out


def cover(h):
    # For each of the weak systems, retain a single obligatory congruence.
    # Choose a small set of such congruences greedily, then verify coverage.
    branches=inequalities(h)
    active=set(range(len(branches)))
    chosen=[]
    while active:
        score={}
        limit=max(12,max(branches[i][0][0] for i in active))
        for i in active:
            for q,U in branches[i]:
                if q<=limit:
                    score.setdefault(U,[]).append((i,q))
        U=max(score,key=lambda v:(len(score[v]),-max(x[1] for x in score[v])))
        bound=max(q for i,q in score[U])
        chosen.append((bound,U))
        active.difference_update(i for i,q in score[U])
    for tests in branches:
        check(any(q<=b and U==V for q,U in tests for b,V in chosen))
    return chosen


def unpack(t):
    while t:
        t,m=divmod(t,512)
        yield m


def possible(core,h):
    a=sum(sum(D[m]) for m in core)
    @cache
    def level(U):
        return val(sum(form(U,m) for m in core))
    return any(all(level(U)>=a-q for q,U in tests) for tests in inequalities(h))


@cache
def lattice(levels,free):
    N=45
    mod=5**N
    n=len(free)
    A=[]
    for i,(u,c) in enumerate(zip(range(1,2*len(levels),2),levels)):
        if c<35:
            a=[entry(m,u) for m in free]+[int(i==j) for j in range(len(levels))]
            A.append([x*5**c%mod for x in a])
    checks=[]
    # Eliminate a column by a pivot of least valuation. Every multiplier is integral.
    while A:
        v,i,j=min(((val(r[j]),i,j) for i,r in enumerate(A) for j in range(n)),
                  default=(N,0,0))
        if v>=N:
            checks.extend((N,r[n:]) for r in A)
            break
        piv=A.pop(i)
        pv=5**v
        checks.append((v,piv[n:]))
        inv=pow(piv[j]//pv,-1,mod)
        for r in A:
            z=r[j]//pv*inv%mod
            for l,x in enumerate(piv):
                r[l]=(r[l]-z*x)%mod
            check(not r[j])
    return tuple((v,tuple(c)) for v,c in reversed(checks))


def passes(core,h,free=(2,3,4)):
    a=sum(sum(D[m]) for m in core)
    rhs=tuple(sum(entry(m,u) for m in core) for u in STEPS)
    def accept(levels):
        for v,c in lattice(levels,free):
            if sum(x*y for x,y in zip(c,rhs))%5**min(a,v):
                return False
        return True
    return any(accept(levels) for levels in maximal(h))


def refined(core,h):
    f=tuple(map(sum,zip(*(D[m] for m in core))))
    n=sum(f)
    hset=set(support(f))
    rhs=tuple(sum(entry(m,u) for m in core) for u in STEPS)
    for levels in maximal(h):
        plus=tuple(c-1 if c<35 and u>1 and u+c-cost(u) not in hset else c for u,c in zip(STEPS,levels))
        if all(sum(x*y for x,y in zip(c,rhs))%5**min(n,v)==0
               for v,c in lattice(plus,(2,3,4))):
            return True
    return False


@cache
def full_profiles(n):
    check(n in (20,21))
    steps=tuple(range(3,n,2))
    masks=set()
    for m in range(1,1<<n,4):
        z=[n-20]
        for u in steps:
            d=(m^(m>>u))&((1<<(n-u))-1)
            z.append(cost(u)+(d&-d).bit_length()-2 if d else 999)
        masks.add(tuple(z))
    print("full profiles",n,len(masks),flush=True)
    worst=[]
    covered=[defaultdict(int) for _ in range(len(steps)+1)]
    for z in sorted(masks,reverse=True):
        bits=(1<<len(worst))-1
        for seen,c in zip(covered,z):
            bits &= seen[c]
            if not bits:
                break
        if not bits:
            index=1<<len(worst)
            worst.append(z)
            for seen,c in zip(covered,z):
                for k in range(min(35,c)+1):
                    seen[k] |= index
                if c==999:
                    seen[c] |= index
    print("maximal",n,len(worst),flush=True)
    return worst


def direct(target):
    pool=[m for m,f in D.items() if all(x<=y for x,y in zip(f,target))]
    def rec(rem,lo,core):
        if not any(rem):
            yield core
            return
        for j in range(lo,len(pool)):
            m=pool[j]
            left=tuple(x-y for x,y in zip(rem,D[m]))
            if min(left)>=0:
                yield from rec(left,j,core+(m,))
    return rec(target,0,())


def half(side):
    # Bounded multiset enumeration by root multiplicity, in descending weight.
    # Store each denominator as one base-512 digit. This is injective.
    bound=(8,5,5,5,5)
    pool=[m for m,f in D.items() if bool(f[3])==side and all(r<=b for r,b in zip(f,bound))]
    out={(0,0,0,0,0):[0]}
    for m in sorted(pool,key=lambda i:-sum(D[i])):
        check(0<m<512)
        for f in sorted(out,key=sum,reverse=True):
            # Strictly increasing weight ensures the current list is still old.
            k=min((b-x)//y for b,x,y in zip(bound,f,D[m]) if y)
            suffix=0
            for h in range(1,k+1):
                suffix=(suffix<<9)+m
                g=tuple(x+h*y for x,y in zip(f,D[m]))
                out.setdefault(g,[]).extend((n<<(9*h))+suffix for n in out[f])
    return out


def paired(front,back,f,h):
    a=sum(f)
    matches=[]
    total=0
    for first,values in front.items():
        last=tuple(x-y for x,y in zip(f,first))
        if last in back:
            total+=len(values)*len(back[last])
            matches.append((values,back[last]))
    found=set()
    for q,U in cover(h):
        modulus=5**(a-q)
        val_m={m:form(U,m)%modulus for m in D}
        @cache
        def residue(i):
            return (residue(i>>9)+val_m[i&511])%modulus if i else 0
        for left,right in matches:
            if len(left)>len(right):
                left,right=right,left
            buckets=defaultdict(list)
            for x in left:
                buckets[(-residue(x))%modulus].append(x)
            for y in right:
                for x in buckets.get(residue(y),()):
                    core=tuple(sorted((*unpack(x),*unpack(y))))
                    check(tuple(map(sum,zip(*(D[m] for m in core))))==f)
                    check(sum(form(U,m) for m in core)%modulus==0)
                    found.add(core)
        residue.cache_clear()
    survivors=[core for core in found if possible(core,h) and passes(core,h) and refined(core,h)]
    print("paired",a,h,total,len(found),"16-label survivors",len(survivors),flush=True)
    if a in (20,21):
        check(f==(a-20,5,5,5,5) and not h)
        survivors=[core for core in survivors if any(admissible(core))]
        print("full",a,len(survivors),survivors,flush=True)
    return survivors


def exceptions():
    # A gap in an unpadded pure O6 list also violates the logarithm.
    check(val(entry(6,1))==2)
    missing=[]
    for a in range(16,36):
        for k in range(a+1):
            core=(6,)*k+(12,)*(a-k)
            if passes(core,0,(2,)):
                missing.append(core)
    print("no residue 4",len(missing),missing[:5],flush=True)
    tiny=[]
    targets=[]
    cnt=Counter()
    for f,h in sparse():
        if f[1:]==(5,5,5,5):
            targets.append((f,h))
            continue
        for core in direct(f):
            cnt[sum(f),h]+=1
            if possible(core,h) and passes(core,h) and refined(core,h):
                tiny.append(core)
    print("direct",sorted(cnt.items()),"survivors",len(tiny),tiny[:5],flush=True)
    front,back=half(True),half(False)
    print("halves",*[sum(map(len,t.values())) for t in (front,back)],flush=True)
    remain=[]
    for f,h in targets:
        remain+=paired(front,back,f,h)
    check(not missing and not tiny)
    check(remain==[(6,6,6,8,9,12,12,13,16,17,18,18,19,24)])
    finish(remain[0])
    print("all exceptions excluded")


def admissible(core):
    n=sum(sum(D[m]) for m in core)
    rhs=tuple(sum(entry(m,u) for m in core) for u in range(1,n,2))
    for levels in full_profiles(n):
        if all(sum(x*y for x,y in zip(c,rhs))%5**min(n,v)==0
               for v,c in lattice(levels,(2,3,4))):
            yield levels


def linear(core,levels):
    a=sum(sum(D[m]) for m in core)
    options=[]
    for triple in combinations([i for i,c in enumerate(levels) if c<a],3):
        U=tuple(2*i+1 for i in triple)
        M=[[entry(m,u) for m in (2,3,4)] for u in U]
        den=det(M)
        e=a-max(levels[i] for i in triple)-val(den)
        options.append((e,U,M,den))
    e,U,M,den=max(options)
    check(e>=3,e)
    rhs=[-sum(entry(m,u) for m in core) for u in U]
    q=5**val(den)
    sol=[]
    for j in range(3):
        x=det([[rhs[i] if l==j else M[i][l] for l in range(3)] for i in range(3)])
        check(x%q==0)
        sol.append(x//q*pow(den//q,-1,5**e)%5**e)
    return e,U,sol


def finish(core):
    a=sum(sum(D[m]) for m in core)
    mult=Counter(j*pow(m,-1,5)%5 for m in core for j in orbit(m))
    levels=list(admissible(core))
    check(a==20 and levels==[(0,2,2,13,14,17,999,999,999,999)])
    e,U,(x,y,z)=linear(core,levels[0])
    X=x+mult[3]
    W=y+z+mult[4]
    t=5**min(val(X),val(W))
    check(e==16 and U==(1,3,5))
    check((x,y,z)==(80815975730,120261582363,107112954868))
    check((X,W)==(80815975750,227374537250))
    check(5**e>t>a and W>=2*t and val(X)==3)
    print("last profile",levels[0],"precision",e,"rows",U)
    print("residues",x,y,z,"X,W",X,W,"t",t)
    for beta in range(1,5):
        # Test the reduced tail on the indicated square.
        u=(beta*(X//t))%5
        size=a+1 if beta!=4 else a+2*t
        determinant=(1+beta if beta!=4 else -beta*u)%5
        check(size<=a+W and determinant and beta*beta%5)
        print("beta",beta,"size",size,"tail determinant",determinant,
              "row",a,"columns",beta,beta)


if __name__=='__main__':
    for h in (0,3,4,5,6,7,8):
        print("h",h,"profiles",len(maximal(h)),"cover",cover(h))
    print("sparse root patterns",sorted(Counter((sum(f),h) for f,h in sparse()).items()))
    exceptions()
