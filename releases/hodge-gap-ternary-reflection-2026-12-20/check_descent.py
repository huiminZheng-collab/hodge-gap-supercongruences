"""Independent tests of the image flags directly from binomial columns."""
from functools import cache
from math import comb


def add(u, v):
    a, b = u
    c, d = v
    r, s = ~(a | b), ~(c | d)
    return ((a & s) | (c & r) | (b & d), (b & s) | (d & r) | (a & c))


def insert(basis, u):
    while u[0] | u[1]:
        bit = (u[0] | u[1]) & -(u[0] | u[1])
        v = basis.get(bit)
        if v is None:
            basis[bit] = u if u[0] & bit else u[::-1]
            return True
        u = add(u, v if u[1] & bit else v[::-1])
    return False


@cache
def columns(h):
    # Before the common output unit, use the two translates at +1 and -1.
    g = (h-1)//2
    mask = (1 << g)-1
    par = tuple(sum(1 << i for i in range(k,g,2)) for k in range(2))
    c = 0, 0
    for i in range(g):
        t = comb(h,i) % 3
        if t:
            c = add(c, (1 << i,0) if t == 1 else (0,1 << i))
    result = []
    for j in range(g):
        m = par[(h+j)%2]
        result.append((c[1] & m, c[0] & m))
        c = add(c, ((c[0]<<1) & mask, (c[1]<<1) & mask))
    return result


def shift_y(v,n,g):
    # (-x)^n after normalization becomes (x^3-x)^n before normalization.
    mask = (1 << g)-1
    q = 1
    while n:
        for _ in range(n % 3):
            a,b = v
            v = add(((a << (3*q)) & mask,(b << (3*q)) & mask),
                    ((b << q) & mask,(a << q) & mask))
        q *= 3
        n //= 3
    return v


def check(h):
    e, odd = divmod(h,2)
    c = columns(h)
    g = len(c)
    basis = {}
    miss = [j for j,v in enumerate(c) if not insert(basis,v)]
    mu = len(miss)
    a = e+2*odd-3*mu
    assert miss == [a+3*k for k in range(mu)]
    line = odd and mu == 1
    if line:
        assert e % 2 and a == e-1 and insert(basis,(1 << (g-1),0)), h
    P = 1
    while 6*P <= h:
        P *= 3
    if h <= 3*P:
        return 0, 0, int(line)
    s = h-3*P
    lower = columns(6*P-h)
    assert g == s+len(lower)
    small, large, shifted = {}, {}, {}
    mask = (1 << s)-1
    for v in c[:s]:
        assert insert(small,(v[0] & mask,v[1] & mask))
        assert insert(large,v)
    for j,v in enumerate(lower):
        # Equal rank increments and inclusion at each prefix imply equality.
        assert insert(large,c[s+j]) == insert(shifted,v)
        assert not insert(large,shift_y(v,s,g)), (h,s,j)
    if not odd and mu and h > 4*P:
        b = 3*P-e
        assert 3*mu <= min(b,P-b) and 2*e+b <= 3*a and a > P
        block = {}
        mask = (1 << a)-1
        for v in c[:b]:
            assert insert(block,(v[0] & mask,v[1] & mask))
    return 1, len(lower), int(line)


if __name__ == "__main__":
    for lo,hi in [(3,54),(55,162),(163,486),(487,729)]:
        stats = list(zip(*(check(h) for h in range(lo,hi+1))))
        print(f"h={lo}..{hi} reflections={sum(stats[0])} prefixes={sum(stats[1])} odd lines={sum(stats[2])}")
