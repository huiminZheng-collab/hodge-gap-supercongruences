"""Direct image support checks for the odd two-dimensional kernel."""
from check_descent import columns, insert, add


def subspace(cols,e):
    pivots = {}
    for v in cols:
        insert(pivots,v)
    generators = []
    for i in range(e-1,-1,-1):
        if 1 << i in pivots:
            continue
        v = [0]*e
        v[i] = 1
        for j in range(i-1,-1,-1):
            if (1 << j) in pivots:
                a,b = pivots[1 << j]
                v[j] = -sum(v[k]*(((a>>k)&1)-((b>>k)&1)) for k in range(j+1,i+1)) % 3
        generators.append(v[::-1])
    return generators


def check(h):
    e = (h-1)//2
    basis = {}
    raw = columns(h)
    if sum(not insert(basis,v) for v in raw) != 2:
        return 0
    q = 1
    while q < e:
        q *= 3
    n = (-h*pow(2,-1,q)) % q
    mask = (1 << e)-1
    cols = []
    for v in raw:
        j,m = 1,n
        while m:
            for _ in range(m % 3):
                a,b = v
                v = add(v,((b << (2*j)) & mask,(a << (2*j)) & mask))
            j,m = j*3,m//3
        cols.append(v)
    w1,w0 = subspace(cols,e)
    assert e % 2 == 0 and w1[0] and w0[1]
    assert all(i % 6 == 1 for i,x in enumerate(w0) if x)
    assert not any(w1[1::2])
    C = subspace(cols[:-4],e)
    assert len(C) == 4
    for code in range(1,81):
        t = [(code//(3**k)) % 3 for k in range(4)]
        u = [sum(a*b for a,b in zip(t,z)) % 3 for z in zip(*C)]
        assert any(u)
        if not any(u[::2]):
            assert u[1] or u[3]
        if all(v == 0 or w != 0 for v,w in zip(u,w1)):
            assert all((v*w1[0]-w*u[0]) % 3 == 0 for v,w in zip(u,w1))
    return 1


if __name__ == "__main__":
    for lo,hi in [(3,81),(83,243),(245,729)]:
        count = sum(check(h) for h in range(lo,hi+1,2))
        print(f"h={lo}..{hi} planes={count} nonzero prefix vectors={80*count}")
