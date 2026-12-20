"""Odd terminal interval. Direct low columns modulo nine and high pairing."""
from math import comb
from check_odd import columns, high
from check_lift import kernels, apply, product


def half_binom2(e, d):
    # [u^d] (1-u^2)^(e+1/2), via integer exponents congruent 3-adically.
    if d < 0 or d % 2:
        return 0
    q = 3
    while q <= d//2:
        q *= 3
    return (-1)**(d//2) * comb((e+pow(2,-1,q)) % q,d//2) % 3


def sparse(a, l, powers):
    u = 1+a+l
    return (2*int(l > 0 and a+l in powers)
            -(1-l)*sum(1+int(s > a) for s in powers if u-s in powers)) % 3


def check(P,b):
    m, n = P+b-1, P+1-2*b
    h = 2*m+1
    A = columns(h)
    assert len(kernels(A[:m])) == b
    powers = [1]
    while powers[-1] < P:
        powers.append(3*powers[-1])
    W = [[0]*m for _ in range(b)]
    # Raw x^i maps to (-J)^i in the Y-coordinate.
    Jneg = [2 if i in powers else 0 for i in range(m)]
    monomial = [1]+[0]*(m-1)
    for i in range(m):
        for a in range(b):
            W[a][i] = sum((2-(r == P))*monomial[m+a-r]
                          for r in powers if r > a) % 3
        monomial = product(monomial,Jneg)[:m]
    assert len(kernels(W+[[0]*m for _ in range(m-b)])) == m-b
    B = [[sparse(a,l,powers) for l in range(b)] for a in range(b)]
    prefactor = [half_binom2(m,i) for i in range(m)]
    for a,w in enumerate(W):
        normalized = product(w[::-1],prefactor)[:m][::-1]
        for i,v in enumerate(normalized):
            delta = m-i
            c = (-1)**i * sum((2-(r == P))*half_binom2(r-a-1,delta+a-r)
                             for r in powers if a < r <= a+delta)
            assert (v-c) % 3 == 0, (P,b,a,i)
        # Integral lift of the specified monomial.
        k = b-1-a
        F = [0]*m
        for j in range(k+1):
            F[n+k+2*j] = (-1)**(k-j)*comb(k,j) % 9
        assert [(-1)**(b-a)*c % 3 for c in F] == high(A,w)
        out = apply(A[:m],F)
        assert not any(v % 3 for v in out)
        series = [0]*m
        for c in reversed(out):
            series = product(series,Jneg)[:m]
            series[0] = c//3
        # The closed formula (6), using the explicit coefficient of J^2.
        for i,y in enumerate(series):
            d = i+1-k
            expected = (int(i == P+k)+h*int(d in powers)+k*int(d == 0)
                        -(h+k)*sum(d-r in powers for r in powers))
            assert (y-expected) % 3 == 0, (P,b,a,i)
        for l,v in enumerate(W):
            t = sum(c*(d//3) for c,d in zip(v,out)) % 3
            assert B[l][a] == t == B[a][l], (P,b,a,l)
            assert not t or (a+l) % 2
    return b, b*b, len(kernels(B))


if __name__ == "__main__":
    for P in (1,3,9,27,81):
        bs = range(1,(P+1)//2+1) if P < 81 else (1,9,14,20,27,40,41)
        pairs,entries,dims = zip(*(check(P,b) for b in bs))
        print("P",P,"sizes",len(bs),"high pairings",sum(pairs),
              "Bockstein entries",sum(entries),"PASS")
        if P == 27:
            print("nullities",*dims)
