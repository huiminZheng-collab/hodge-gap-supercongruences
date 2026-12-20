"""Direct lifted digit columns, full flags and kernel corrections at three."""
from functools import cache
from math import comb


def product(a, b):
    c = [0]*(len(a)+len(b)-1)
    for j, x in enumerate(a):
        if x:
            for i, y in enumerate(b):
                c[i+j] += x*y
    return [x % 9 for x in c]


def combine(n, *terms, mod=3):
    out = [0]*n
    for shift, coef, f in terms:
        for j in range(max(0,-shift), min(n-shift, len(f))):
            out[j+shift] += coef*f[j]
    return [x % mod for x in out]


@cache
def V(k):
    # V(X)^k
    return product(V(k-1), [0,2,-3,1]) if k else [1]


@cache
def Y(k):
    return [0]*k+[x for j in range(k+1)
                  for x in ((-1)**(k-j)*comb(k,j) % 3, 0)][:-1]


def columns(e):
    g = e-1
    left = [comb(2*e,i) % 9 for i in range(g)]
    right = [c*pow(5,2*e-i,9) % 9 for i,c in enumerate(left)]
    out = []
    for j in range(g):
        out.append(combine(g,(0,1,left),(0,1,right),mod=9))
        left = combine(g,(0,1,left),(1,1,left),mod=9)
        right = combine(g,(0,2,right),(1,1,right),mod=9)
    return out


def kernels(M):
    size = len(M)
    pivots = {}
    basis = {}
    for i, col in enumerate(M):
        r = [x % 3 for x in col] + [int(j == i) for j in range(size)]
        for j, v in pivots.items():
            if r[j]:
                r = [(x-r[j]*y) % 3 for x, y in zip(r, v)]
        j = next((j for j in range(size) if r[j]), None)
        if j is None:
            basis[i] = r[size:size+i+1]
        else:
            pivots[j] = [x*r[j] % 3 for x in r]
    return basis


def lift0(n, f):
    a = product(V(n)[n:], f)
    hs = []
    for i in range(n):
        t = -a[i]*pow(2,-i,9) % 9
        hs.append(t)
        if t:
            v = V(i)
            for k in range(i, len(v)):
                a[k] = (a[k]+t*v[k]) % 9
    assert not any(a[:n]) and not any(a[2*n+len(f):])
    a = a[:2*n+len(f)]
    assert all(not hs[i] for i in range(n) if 3*i >= len(a))
    assert all(hs[i] % 3 == 0 for i in range(n) if 3*i >= len(a)-2)
    return a[n:], [x % 3 for x in hs]


def correction(P, m, f, h):
    n = 3*P-2*m
    j = len(f)-1
    assert (2*m+j) % 3 == 0 and not any(f[1-j%2::2])
    assert all(x == 0 for i,x in enumerate(h) if 3*i >= n)
    if not any(h):
        return [0]*(n+j+1)
    d = (2*m+j)//3
    B, Q = P+d-2*m, (2*n+j)//3
    assert 0 < B < P and m < P and not any(h[B:])
    # Recover C and D directly by elimination in the basis Y^i, XY^i.
    rem = [0]*(2*m)+f
    C, D = [0]*(d+1), [0]*d
    for k in range(3*d,-1,-1):
        if not rem[k]:
            continue
        i,r = divmod(k,3)
        assert r in (0,1)
        (C if r == 0 else D)[i] = rem[k]
        rem = combine(len(rem),(0,1,rem),(r,-rem[k],Y(i)))
    p, L = 1,[0]*(P+1)
    while p <= P:
        L[p] = 1
        p *= 3
    assert not any(combine(2*m+B,(0,1,C),(0,-1,product(L,D)),(2*m,-1,h)))
    S = [(n+i)*h[i] % 3 for i in range(B)]
    J = combine(B+1,(P+1-2*m,1,D),(0,n*(1-j%2),h))
    assert S[0] == J[0]
    T = combine(B,(-1,1,J),(-1,-1,S))
    V1 = combine(Q,(P,1,h),(0,1,product(L[1:],S)),(0,-1,product(L,T)))
    W1 = combine(Q,(0,-1,product(L[1:],S)),(0,1,T))
    U = combine(n,(0,1,product(L,V1)),(0,-1,product(L,product(L,W1))))
    assert not any(U[Q+1:])
    parts = [(r,v,Y(i)) for r,a in enumerate((U,V1,W1)) for i,v in enumerate(a) if v]
    R = combine(3*Q+1,*parts)
    assert not any(R[:n])
    return R[n:]



def apply(M,f):
    return combine(len(M),*((0,x,v) for x,v in zip(f,M) if x),mod=9)


def check(P, m, ordinary=True):
    n = 3*P-2*m
    L, H = columns(m), columns(m+n)
    lo, hi = kernels(L), kernels(H)
    assert [n+i for i in lo] == list(hi)
    assert not kernels([c[:n] for c in H[:n]])
    compared, corrected = 0,0
    ypow = [0]*n+[v for i in range(n+1)
                    for v in ((-1)**(n-i)*comb(n,i) % 9,0)]
    if ordinary:
        for j, col in enumerate(L):
            f = [0]*j+[1]
            g, h = lift0(n,f)
            assert len(g) == n+j+1 and g[-1] % 3 == 1
            assert not any((a-b) % 3 for a,b in zip(apply(H,g), product(ypow,col)))
            compared += 1
    for j,f in lo.items():
        g0, h = lift0(n,f)
        R = correction(P,m,f,h)
        corrected += any(R)
        g = [(a+3*r) % 9 for a,r in zip(g0,R)]
        assert len(g) == n+j+1 and g[-1] % 3 == 1
        want = product(ypow,apply(L,f))[:len(H)]
        assert apply(H,g) == want, (P,m,n,j)
        assert not any(x % 3 for x in want)
    return compared,len(lo),corrected


if __name__ == "__main__":
    for P in (3,9,27):
        all_runs = [check(P,m) for m in range(1,(3*P+1)//2)]
        print("P",P,"sizes",len(all_runs),"flag columns, kernel lifts, nonzero corrections",
              tuple(map(sum,zip(*all_runs))),"PASS")
    sizes = (4,5,13,14,38,40,41,53,58,62,67,70,79,82,94,103,121)
    all_runs = [check(81,m,False) for m in sizes]
    print("P",81,"sample sizes",len(all_runs),"kernel lifts, nonzero corrections",
          tuple(map(sum,zip(*all_runs)))[1:],"PASS")
