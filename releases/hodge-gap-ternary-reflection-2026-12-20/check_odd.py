"""Odd reflection tests on low and high columns, using integer arithmetic."""
from math import comb
from check_lift import combine, product, kernels, apply, lift0, Y
from check_pairing import T


def columns(h):
    # Shifted monomials, unnormalized output. Through h-1 for the high pairing.
    g = h//2
    a = [comb(h,i) % 9 for i in range(g)]
    b = [x*pow(5,h-i,9) % 9 for i,x in enumerate(a)]
    M = []
    for _ in range(h):
        M.append(combine(g,(0,1,a),(0,1,b),mod=9))
        a = combine(g,(0,1,a),(1,1,a),mod=9)
        b = combine(g,(0,2,b),(1,1,b),mod=9)
    return M


def high(M, covector):
    # The paired-basis kernel vector, written in X=t+1.
    h = len(M)
    g = h//2
    q = [sum(x*y for x,y in zip(covector,col)) % 3 for col in M]
    assert not any(q[:g])
    v = [0]*h
    for r in range(g,h):
        c = sum((-1)**(r-k)*T(r,k)*q[k] for k in range(g,r+1)) % 3
        d = sum(T(r,k)*q[k] for k in range(g,r+1)) % 3
        s = h-1-r
        for i in range(s+1):
            v[i] += (-1)**r * T(s,i)*((-1)**(s-i)*c-d)
    v = [x % 3 for x in v]
    assert not any(v[g:]) and any(v[:g])
    assert not any(x % 3 for x in apply(M[:g],v[:g]))
    return v[:g]


def correction(P,h,f,H):
    n = 3*P-h
    j = len(f)-1
    d,r = divmod(h+j,3)
    assert not r and d <= h//2 and not any(f[1-j%2::2])
    assert not any(x for i,x in enumerate(H) if 3*i >= n)
    if not any(H):
        return [0]*(n+j+1)
    B = P+d-h
    Q = P+B
    assert 0 < B < P and not any(H[B:])
    rem = [0]*h+f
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
    assert not any(combine(h+B,(0,1,C),(0,-1,product(L,D)),(h,-1,H)))
    S = [(n+i)*H[i] % 3 for i in range(B)]
    J = combine(B+1,(P+1-h,1,D),(0,n*int(H[0] != 0),H))
    assert (n*H[0]*D[0]) % 3 == 0
    assert S[0] == J[0]
    T = combine(B,(-1,1,J),(-1,-1,S))
    V1 = combine(Q,(P,1,H),(0,1,product(L[1:],S)),(0,-1,product(L,T)))
    W1 = combine(Q,(0,-1,product(L[1:],S)),(0,1,T))
    U = combine(n,(0,1,product(L,V1)),(0,-1,product(L,product(L,W1))))
    assert not any(U[Q+1:])
    parts = [(r,v,Y(i)) for r,a in enumerate((U,V1,W1)) for i,v in enumerate(a) if v]
    R = combine(3*Q+1,*parts)
    assert not any(R[:n])
    return R[n:]


def check(P,m,all_flags):
    h = 2*m+1
    n = 3*P-h
    g = m+n
    A, B = columns(h), columns(6*P-h)
    lo, hi = kernels(A[:m]), kernels(B[:g])
    assert [i+n for i in lo] == list(hi)
    assert not kernels([c[:n] for c in B[:n]])
    weights = [(-1)**(n-i)*comb(n,i) % 9 for i in range(n+1)]
    ypow = [0]*n+[v for w in weights for v in (w,0)]
    if all_flags:
        for i in range(m):
            f = [0]*i+[1]
            v, H = lift0(n,f)
            assert len(v) == n+i+1 and v[-1] % 3 == 1
            assert not any((x-y) % 3 for x,y in zip(apply(B[:g],v),product(ypow,A[i])))
    corrected = 0
    for i,f in lo.items():
        v,H = lift0(n,f)
        r = correction(P,h,f,H)
        corrected += any(r)
        v = [(x+3*y) % 9 for x,y in zip(v,r)]
        assert len(v) == n+i+1 and v[-1] % 3 == 1
        assert apply(B[:g],v) == product(ypow,apply(A[:m],f))[:g]
    W = kernels([list(v) for v in zip(*B[:g])])
    assert len(W) == len(lo)
    for cov in W.values():
        cov = cov+[0]*(g-len(cov))
        # n is even. Restriction in raw coordinates uses x^n (1-x^2)^n.
        raw = [sum(weights[i] * cov[n+s+2*i]
                   for i in range(min(n,(m-1-s)//2)+1)) % 3 for s in range(m)]
        f = high(A,raw)
        F = high(B,cov)
        R = product([v for w in weights for v in (w,0)],f)
        assert [x % 3 for x in R[n:n+g]] == F
    return m if all_flags else 0, len(lo), corrected


if __name__ == "__main__":
    for P in (3,9,27):
        vals = [check(P,m,True) for m in range((3*P-1)//2)]
        print("P",P,"sizes",len(vals),"flag columns, kernel pairs, corrections",
              tuple(map(sum,zip(*vals))),"PASS")
    sizes = (1,2,7,9,15,35,40,42,61,72,78,82,90,99,111,120)
    vals = [check(81,m,False) for m in sizes]
    print("P",81,"sample sizes",len(vals),"kernel pairs and corrections",
          tuple(map(sum,zip(*vals)))[1:],"PASS")
