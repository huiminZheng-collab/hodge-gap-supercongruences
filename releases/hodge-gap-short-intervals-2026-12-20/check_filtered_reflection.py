"""Compare the filtered reflection with the three original translates."""
from check_super import add, power, require, times
from check_beyond_support import extend


def reflect(h):
    if h <= 2:
        return []
    P = 1
    while h >= 6*P:
        P *= 3
    g = (h+1)//2-1
    mask = (1 << g)-1
    if h <= 3*P:
        v = 1 << (3*P-h), 0
        result = []
        for _ in range(g+1-P):
            result.append(v)
            a, b = times(v, 2, True, mask)
            v = (b << 1) & mask, (a << 1) & mask
        return result
    s = h-3*P
    result = []
    for a, b in reflect(6*P-h):
        if s & 1:
            a, b = b, a
        a, b = power((a, b), 2, True, s, (1 << (g+s))-1)
        result.append((a >> s, b >> s))
    return result


def check(h):
    g = (h+1)//2-1
    mask = (1 << g)-1
    par = [sum(1 << m for m in range(i,g,2)) for i in (0,1)]
    pivots = {}
    missing, cols = [], []
    v = power((1,0), 1, False, h, mask)
    for j in range(g):
        t = par[(h+j)%2]
        col = v[1] & t, v[0] & t
        cols.append(col)
        if not extend(pivots, col):
            missing.append(j)
        v = times(v, 1, False, mask)
    basis = reflect(h)
    require(len(basis) == len(missing), h, "dimension")
    for l, (m, (a,b)) in enumerate(zip(missing, basis)):
        require(m == h//2 + 2*(h%2)-3*len(basis)+3*l, h, m, "pivot")
        require(a.bit_length()==m+1 and b.bit_length()<=m, h,m,"degree")
        if l:
            x,y=times(basis[l-1], 2, True, mask)
            require((a,b)==(y << 1,x << 1), h, m, "compatibility")
        out = (0,0)
        for j in range(m+1):
            if a >> j & 1:
                out=add(out, cols[j])
            if b >> j & 1:
                out=add(out, cols[j][::-1])
        require(out==(0,0),h,m,"translated output")
    return len(basis)


if __name__ == "__main__":
    for lo, hi in ((3,54),(55,162),(163,486),(487,1458)):
        nullities = [check(h) for h in range(lo,hi+1)]
        print(f"h={lo}..{hi} sizes={len(nullities)} generators={sum(bool(n) for n in nullities)} vectors={sum(nullities)}")
