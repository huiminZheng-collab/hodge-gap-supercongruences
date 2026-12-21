"""Two necessary congruences for the low-label branch at five.

Python 3.10+, standard library only. No files are read or written.
"""
from collections import defaultdict
from fractions import Fraction
from functools import cache
from math import factorial, gcd, prod, isqrt

PREC = 35
P = 5**PREC
U = (0,3,5,7)
FREE = (2,3,4)


def check(ok,*details):
    if not ok:
        raise ArithmeticError(details)


def v(x):
    if not x:
        return PREC+100
    n = 0
    while x%5==0:
        n += 1
        x //= 5
    return n


def weight(m):
    return sum(gcd(i,m)==1 for i in range(1,m//5+1))


@cache
def primes(m):
    return tuple(p for p in range(2,m+1)
                 if m%p==0 and all(p%j for j in range(2,isqrt(p)+1)))


def jordan(m,k):
    z = m**k
    for p in primes(m):
        z -= z//p**k
    return z


@cache
def row(m,u):
    phi = jordan(m,1)
    if u:
        return jordan(m,u)-phi
    M = m**phi*prod(p**(phi//(p-1)) for p in primes(m))
    s = pow(M,4*P,5*P*P)
    y,r = divmod(s-1,5*P)
    check(r==0)
    return y


def det(steps,cols):
    if not steps:
        return 1
    return sum((-1)**i*row(m,steps[0])*det(steps[1:],cols[:i]+cols[i+1:])
               for i,m in enumerate(cols))


def make_table():
    cof = [(-1)**i*det(U[:i]+U[i+1:],FREE) for i in range(4)]
    check(list(map(v,cof))==[2,2,1,2])
    def entries(m):
        integers = sum(c*row(m,u) for c,u in zip((-820,273,-30,1),(3,5,7,9)))
        d,r = divmod(integers,factorial(9))
        check(r==0)
        signed = sum(c*row(m,u) for c,u in zip(cof,U))
        check(signed==det(U,(m,)+FREE))
        return d,signed
    check(all(entries(m)==(0,0) for m in FREE))
    items = []
    for m in range(6,3600):
        if m%5==0:
            continue
        a = weight(m)
        if a>35:
            continue
        d,signed = entries(m)
        check(d>0 and a>0)
        items.append((m,a,d,signed%P))
    print("eligible",len(items),"maximum denominator",max(m for m,*_ in items))
    return sorted(items,key=lambda z:(-Fraction(z[2],z[1]),z[0]))


def tails(items,bound):
    # All sorted multisets of weight up to bound. Store the first index to
    # test compatibility with an arbitrary sorted prefix.
    groups = [[] for _ in range(bound+1)]
    prefix = []
    def visit(j,t,d,s):
        groups[t].append((prefix[0] if prefix else len(items),d,s,tuple(prefix)))
        for i in range(j,len(items)):
            _,a,z,w = items[i]
            if t+a<=bound:
                prefix.append(i)
                visit(i,t+a,d+z,s+w)
                prefix.pop()
    visit(0,0,0,0)
    return groups


def enumerate_cores(items,top=35,low=16,tail=5):
    n = len(items)
    groups = tails(items,tail)
    print("tails",list(map(len,groups)))
    # Exact suffix maxima for a fixed weight. The value -1 means infeasible.
    best = [[-1]*(n+1) for _ in range(top+1)]
    best[0] = [0]*(n+1)
    choices = [[] for _ in range(top+1)]
    start = [[0]*n for _ in range(top+1)]
    for t in range(1,top+1):
        for i in reversed(range(n)):
            _,a,d,s = items[i]
            best[t][i] = best[t][i+1]
            if a<=t and best[t-a][i]>=0:
                best[t][i] = max(best[t][i],d+best[t-a][i])
        for i,(_,a,d,s) in enumerate(items):
            start[t][i] = len(choices[t])
            if a<=t and best[t-a][i]>=0:
                choices[t].append((best[t][i],d+best[t-a][i],i,t-a,d,s))
    saved = []
    for A in range(top,low-1,-1):
        mod = 5**(A-10)
        aux = 5**(A-6)
        short = []
        for group in groups:
            lookup = defaultdict(list)
            for i,d,s,part in group:
                lookup[d%mod].append((i,s,part))
            short.append(lookup)
        path = []
        visits = positives = accepted = 0
        def walk(j,t,d,s):
            nonlocal visits,positives,accepted
            visits += 1
            if t<=tail:
                for i,value,part in short[t].get((-d)%mod,()):
                    if i>=j:
                        positives += 1
                        if (s+value)%aux==0:
                            sol = tuple(path)+part
                            check(sum(items[l][1] for l in sol)==A)
                            check(sum(items[l][2] for l in sol)%mod==0)
                            check(sum(items[l][3] for l in sol)%aux==0)
                            core = tuple(sorted(items[l][0] for l in sol))
                            accepted += 1
                            saved.append(core)
                return
            target = mod-d%mod
            options = choices[t]
            for k in range(start[t][j],len(options)):
                upper,specific,i,left,x,y = options[k]
                if upper<target:
                    break
                if specific<target:
                    continue
                if left==0 and x%mod!=target%mod:
                    continue
                path.append(i)
                walk(i,left,d+x,s+y)
                path.pop()
        walk(0,A,0,0)
        print("a",A,"visits",visits,"positive",positives,"two rows",accepted,flush=True)
    check(len(set(saved))==len(saved))
    return saved


def h_value(core):
    q = [1]
    for m in core:
        for i in range(1,m//5+1):
            if gcd(i,m)==1:
                r = i*pow(m,-1,5)%5
                q = [(r*x+y)%5 for x,y in zip(q+[0],[0]+q)]
    return max((i for i in range(2,len(q)-1) if q[i]),default=0),q


def main():
    items = make_table()
    check(len(items)==255 and max(m for m,*_ in items)==588)
    saved = enumerate_cores(items)
    check(saved==[(6,9,22,24,38,63)])
    core = saved[0]
    h,q = h_value(core)
    check(sum(map(weight,core))==16 and h==14)
    print("survivor",core,"h",h,"Q low to high",q)
    z = v(sum(det((0,3,5,11),(m,)+FREE) for m in core))
    check(z==4 and z<16-10)
    print("step 11 valuation",z,"required",16-10)
    print("PASS")


if __name__=='__main__':
    main()
