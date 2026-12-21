"""Independent audit at deletion weight 16 after the single-core cutoff.
Requires python-flint. No project imports or external data.
"""
from collections import Counter
from math import gcd, prod
from functools import cache
from flint import nmod_mat, nmod_poly

cases = ((23,4),(84,4),(88,2),(132,2),(164,1),(176,1),(258,1),(294,1))
steps = (0,3,5,7,9,11,13,15)
mod = 5**16


def check(ok):
    if not ok:
        raise ArithmeticError("certificate failed")


def val(t):
    if not t:
        return 1000
    i = 0
    while t % 5 == 0:
        t //= 5
        i += 1
    return i


@cache
def stats(m):
    primes = [p for p in range(2,m+1) if not m%p and all(p%j for j in range(2,p))]
    phi = prod(p-1 for p in primes) * (m//prod(primes))
    M = pow(m,phi,5*mod) * prod(pow(p,phi//(p-1),5*mod) for p in primes)
    t = (pow(M,4,5*mod)-1)//5
    # log(1+5t)/5 mod 5^16. For j>=21, j-1-v5(j)>=16.
    L = sum((-1)**(j-1)*5**(j-1-val(j))*t**j*pow(j//5**val(j),-1,mod)
            for j in range(1,21)) % mod
    def T(u):
        return (prod(p**u-1 for p in primes)*(m//prod(primes))**u - phi) % mod
    return (L,)+tuple(T(u) for u in steps[1:])


def det(a,b,c):
    x,y,z = a
    u,v,w = b
    h,i,j = c
    return (x*(v*j-i*w) + y*(h*w-u*j) + z*(u*i-h*v))


def lock(columns):
    a,b,c,d = (row[:3] for row in columns)
    D = det(a,b,c)
    check(val(D)==2)
    nums = (det(d,b,c),det(a,d,c),det(a,b,d))
    check(all(t%25 == 0 for t in nums))
    x,y,z = (t//25*pow(D//25,-1,5**10) % 5**10 for t in nums)
    check(all((a[i]*x+b[i]*y+c[i]*z-d[i])%5**10==0 for i in range(3)))
    return x,(y+z)%5**10, D//25 % 5


def operator(m,k,x,w,phase,n):
    # Unreduced positive representatives, adjusted to the requested phase.
    x += ((phase-x-w)%4)*5**10
    T = nmod_poly([0,1],5)
    R = T**n
    d = x + 2*w + k*sum(gcd(j,m)==1 for j in range(m))
    check(n<=625 and w>=n and (d-1)//2 >= n)
    out = (1-T**4).pow_mod((-d*pow(2,-1,625))%625,R)

    def local(h,b):
        f = T**0
        for i in range(1,h):
            if gcd(i,h)!=1:
                continue
            for j in range(1,(i*pow(h,-1,5)-1)%5+1):
                f *= (T+b+j)*pow(j,-1,5)
        return f

    for b in range(5):
        check(local(3,b) == local(4,b))
        if b>=2:
            check(not local(3,b)[0])
        else:
            check(int(local(2,b)[0])==int(local(3,b)[0])==1+2*b)

    def shifted(b):
        v = out * local(m,b).pow_mod(k,R) * local(2,b).pow_mod(x,R)
        return v * local(3,b).pow_mod(w,R) % R
    A,B = shifted(0),shifted(1)
    check(all(not B[i] for i in range(16)) and B[16] and A[0]==1)
    cols = []
    for j in range(n):
        f = A + B
        cols.append([int(f[i]) for i in range(n)])
        A,B = A*T%R, B*(T+1)%R
    H = list(zip(*cols))
    check(all(H[i][i]==1 and not any(H[i][i+1:16]) for i in range(16)))
    D = int(nmod_mat(cols,5).det())
    # A simultaneous nonzero in columns 0 and 1 suffices when present.
    bridges = [i for i,row in enumerate(H) if row[0] and row[1]]
    bridge = (bridges[0],H[bridges[0]][0],H[bridges[0]][1]) if bridges else None
    if n > 17:
        # Second determinant check by elementary elimination over F5.
        # Track every leading square without reusing FLINT's determinant.
        units = leading_units(H)
        check(units and units[-1]==(n,D))
        print("  first unit beyond 16",units[0])
        if m==132:
            check(phase==2 and n==316 and D==2 and units[0]==(266,3))
            check([k for k,d in units]==list(range(266,317)))
            check(int(nmod_mat([v[:266] for v in cols[:266]],5).det())==3)
        else:
            check(units==[(n,D)])
    return D,bridge

def all_losses():
    n = Counter()
    for a in range(1,2**16,4):
        labels = [(a>>i)&1 for i in range(16)]
        loss = [1]
        for u in steps[1:]:
            pos = next((i for i in range(16-u) if labels[i] != labels[i+u]),16)
            fee = (u-1-val(u-1) if u%4==1 else u) + pos
            loss.append(min(fee,16))
        n[tuple(loss)] += 1
    check(sum(n.values()) == 2**14)
    return n


def solvable(columns, losses):
    # Row multiplication to common modulus, then pivot on the smallest
    # valuation. A pivot of order s needs its RHS divisible by 5^s.
    E = [[t*5**fee % mod for t in row] for fee,row in zip(losses,zip(*columns))
         if fee < 16]
    while E and len(E[0])>1:
        s,i,j = min((val(t),i,j) for i,r in enumerate(E) for j,t in enumerate(r[:-1]))
        if s>=16:
            break
        P = E.pop(i)
        if P[-1] % (5**s):
            return False
        pivot = P.pop(j)
        inv = pow(pivot//5**s,-1,mod)
        for r in E:
            c = r.pop(j)//5**s * inv % mod
            r[:] = [(t-c*h)%mod for t,h in zip(r,P)]
    return all(r[-1]==0 for r in E)


def leading_units(H):
    # Insert rows in order, pivot at the first free column.  A leading
    # square is invertible exactly when all pivots are in that square.
    pivots = {}
    d = 1
    found = []
    for i,r in enumerate(H):
        a = list(r)
        for j,u in pivots.items():
            if a[j]:
                a[j:] = [(x-a[j]*y)%5 for x,y in zip(a[j:],u)]
        j = next((k for k,t in enumerate(a) if t),None)
        if j is None:
            break
        check(j not in pivots)
        d = d*a[j]*(-1)**sum(t>j for t in pivots) % 5
        pivots[j] = [v*pow(a[j],-1,5)%5 for v in a[j:]]
        if i>=16 and max(pivots)==i:
            found.append((i+1,d))
    return found


def main():
    L = all_losses()
    print("16 labels: words, distinct clipped losses",sum(L.values()),len(L))
    minimum = 5**10
    for m,k in cases:
        check(k*sum(gcd(i,m)==1 for i in range(5,m,5)) == 16)
        columns = tuple(stats(i) for i in (2,3,4)) + (tuple(-k*t for t in stats(m)),)
        hist = Counter()
        for fees,count in L.items():
            if solvable(columns,fees):
                hist[fees[:3]] += count
        check(hist == ({(1,4,4):2} if m==164 else {(1,3,4):4}))
        x,w,unit = lock(columns)
        minimum = min(minimum,w)
        print("core",m,"mult",k,"label losses and counts",dict(hist))
        print("det/25 mod5",unit,"x,w mod5^10",(x,w),"mod625",(x%625,w%625))
        critical = 0 if m in (258,294) else 2
        for phase in range(4):
            D0,bridge = operator(m,k,x,w,phase,17)
            check((D0==0)==(phase==critical))
            n,D = 17,D0
            if phase==critical:
                n = {132:316,164:26}.get(m,66)
                D,bridge = operator(m,k,x,w,phase,n)
            check(D and bridge and bridge[0]==(21 if (m,phase)==(164,2) else 16))
            print("phase",phase,"det17",D0,"size,det",(n,D),"i,H_i0,H_i1",bridge)
    check(minimum==126984)
    print("minimum canonical w",minimum)
    print("PASS")


if __name__=="__main__":
    main()
