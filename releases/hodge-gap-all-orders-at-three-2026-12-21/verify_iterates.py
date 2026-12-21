"""Independent verification for jordan-and-iterates.md.

This implementation uses Möbius inversion for orbit factorials, sums all
permitted digit words at once, centers by a scalar convolution and computes
the next ternary digit by (D). It imports neither of the first two scripts.
"""

if not __debug__:
    raise RuntimeError("Run without Python optimization or use replay.py")

from functools import lru_cache
from math import gcd


def unit(x):
    e = 0
    while x%3==0:
        x //= 3
        e += 1
    return e,x


@lru_cache(None)
def mobius(n):
    if n==1:
        return 1
    return -sum(mobius(i) for i in range(1,n) if n%i==0)


@lru_cache(None)
def divisors(m):
    return [(d,mobius(m//d)) for d in range(1,m+1) if m%d==0]


@lru_cache(None)
def phi(m):
    return sum(gcd(i,m)==1 for i in range(1,m))


def count(m):
    return sum(mobius(m//d)*(d//3) for d,_ in divisors(m))


def all_rows():
    # The finite bound from section 2. Use increasing divisor sums.
    num = [0]*16001
    for d in range(1,16001):
        num[d] += d//3
        for t in range(2*d,16001,d):
            num[t] -= num[d]
    types = [m for m in range(4,16001) if m%3 and num[m]<=47]
    assert len(types)==153 and max(types)==350
    assert all(num[m]==count(m) for m in types)
    # Upper bound with m^5 instead of the exact moment.
    C = [[0]*48]
    D = {}
    for m in types:
        D[m] = sum(mu*(i**5-5*i**3+4*i) for i,mu in divisors(m))
        assert D[m]>0 and D[m]%360==0
        row = C[-1].copy()
        for j in range(num[m],48):
            row[j] = max(row[j],row[j-num[m]]+m**5)
        C.append(row)
    def generate(n,budget,value,mod):
        if not budget:
            if value%mod==0:
                yield ()
            return
        if n==0 or value//mod==(value+C[n][budget])//mod:
            return
        m = types[n-1]
        yield from generate(n-1,budget,value,mod)
        if num[m]<=budget:
            for tail in generate(n,budget-num[m],value+D[m],mod):
                yield (m,)+tail
    for a in range(3,48):
        lists = list(generate(len(types),a,0,40*3**max(a-4,2)))
        assert a<18 or not lists
        if lists:
            yield a,lists


MOD = 3**34
factorials = [(0,1)]


def factorial(n):
    while len(factorials)<=n:
        i,x = unit(len(factorials))
        r,y = factorials[-1]
        factorials.append((r+i,x*y%MOD))
    return factorials[n]


@lru_cache(None)
def A(m,n):
    e = 0
    v = 1
    for d,mult in divisors(m):
        if mult:
            t,r = factorial(d*n)
            e += mult*t
            v = v*pow(r,mult,MOD)*pow(d,-n*d*mult,MOD)%MOD
    t,r = factorial(n)
    e -= phi(m)*t
    assert e>=0
    return e,v*pow(r,-phi(m),MOD)%MOD


@lru_cache(None)
def quotient(m,n,t):
    e,v = A(m,t)
    f,w = A(m,n)
    assert e>=f
    return v*pow(w,-1,MOD)*pow(3,e-f,MOD)%MOD


@lru_cache(None)
def words(i,full):
    if i==0:
        return [0]
    return [3*x+b for x in words(i-1,full) for b in range(3 if full else 2)]


def verify(a,seq,depth):
    h0 = sum(map(phi,seq))-2*a

    @lru_cache(None)
    def coeff(i,n,full):
        arr = []
        for x in words(i,full):
            t = 3**i*n+x
            p = 1
            for m in seq:
                p = p*quotient(m,n,t)%MOD
            arr.append((p,quotient(2,n,t)))
        return arr

    def W(i,n,k,full):
        H = lambda j,m:sum(p*pow(q,k,MOD) for p,q in coeff(j,m,full))%MOD
        # w_i(n) = H_i(n) + sum_{j=1}^i d_j H_{i-j}(n), with w_i(0)=0.
        ds = [1]
        for j in range(1,i+1):
            t = -sum(ds[b]*H(j-b,0) for b in range(j)) % MOD
            ds.append(t)
        return sum(ds[j]*H(i-j,n) for j in range(i+1))%MOD

    def pass_at(i,k,full):
        return all(W(i,n,k,full)%3**(a*(i+1))==0 for n in (3,6,9,12))

    for k in range(a*depth-h0):
        if all(pass_at(i,k,True) for i in range(1,depth+1)):
            raise AssertionError(('finite',a,seq,k))
    for parity in range(2):
        k = parity
        old = 0
        for i in range(1,depth+1):
            cap = (i+1)*(a-1)
            for r in range(old,cap):
                v = W(i,3,k,False)
                if v%3**(i+1+r):
                    break
                # Since 2 = -1 modulo three, this adds minus the
                # current residue times 3^r modulo 3^(r+1).
                k += 2*3**r*(v//3**(i+1+r)%3)
            if not pass_at(i,k,False):
                break
            old = cap
        else:
            raise AssertionError(('infinite',a,seq,k))
    coeff.cache_clear()


if __name__=='__main__':
    total = 0
    for a,lists in all_rows():
        depth = 5 if a==3 else 2 if a in (4,5) else 1
        for seq in lists:
            verify(a,seq,depth)
        print(a,len(lists),'at depth',depth,'none left')
        total += len(lists)
    print('nonhalf lists tested =',total)
