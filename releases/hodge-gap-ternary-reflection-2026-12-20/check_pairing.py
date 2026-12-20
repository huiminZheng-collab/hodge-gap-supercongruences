"""Full high columns and paired second digit for the explicit reflection interval."""
from math import comb
from functools import cache
from check_lift import columns, Y, product, apply, combine


@cache
def T(i, j):
    return comb(i, j) % 3


def weight(P, e, j):
    # Interpolation vector h_j and the covector of (3) on the raw digit output.
    g = e-1
    h = [int((i-j) % 2 == 1)*T(i,j) for i in range(P)]+[0]*(e-P)
    h[P+j] = 1
    w = [(-1)**(1+y)*sum((-1)**i*a*T(y+i, i) for i,a in enumerate(h) if a) % 3
         for y in range(g,0,-1)]
    pref = [T(e+k//2-1, k//2) if k % 2 == 0 else 0 for k in range(g)]
    return w, product(w[::-1],pref)[:g][::-1]


def shifted(e):
    # Unnormalized digit columns of X^j through j=2e-1.
    M = columns(e)
    g = e-1
    a = [T(2*e,i) for i in range(g)]
    b = [u*(-1)**i for i,u in enumerate(a)]
    for j in range(2*e):
        col = [(x+y) % 3 for x,y in zip(a,b)]
        if j < g:
            assert col == [x % 3 for x in M[j]]
        else:
            M.append(col)
        a = [(x+y) % 3 for x,y in zip(a,[0]+a)]
        b = [(-x+y) % 3 for x,y in zip(b,[0]+b)]
    return M


def high(e, q):
    # In characteristic three t+z+1=(t-1)+(z-1).
    # q tests shifted monomials in X=z+1.
    rmax = 2*e-1
    g = e-1
    assert not any(q[:g])
    v = [0]*(rmax+1)
    for r in range(g,rmax+1):
        c = sum((-1)**(r-k)*T(r,k)*q[k] for k in range(g,r+1)) % 3
        d = sum(T(r,k)*q[k] for k in range(g,r+1)) % 3
        s = rmax-r
        for i in range(s+1):
            v[i] += (-1)**r * T(s,i)*(d-(-1)**(s-i)*c)
    v = [x % 3 for x in v]
    assert not any(v[g:])
    return v[:g]


def expected(P, b, e, j):
    n = P-2*b
    terms = [(0,(-1)**(k+a+1)*T(k,a),Y(b-1-k))
             for a in range(j//3+1) for k in [j-2*a]]
    D = combine(3*b-2,*terms)
    if e == P+b:
        ans = [0]*n+D
    else:
        factor = [(-1)**(n-i//2)*T(n,i//2)*(1-i%2) for i in range(2*n+1)]
        ans = product(D,factor)
    return [x % 3 for x in ans]+[0]*(e-1-len(ans))


def check(P,b):
    weights = []
    for e in (P+b,2*P-b):
        g = e-1
        M = shifted(e)
        W, R = zip(*(weight(P,e,j) for j in range(b)))
        weights.append(W)
        for j, r in enumerate(R):
            q = [sum(x*y for x,y in zip(r,col)) % 3 for col in M]
            f = high(e,q)
            assert f == expected(P,b,e,j), (P,b,e,j,f)
            beta = apply(M[:g],f)
            assert not any(x % 3 for x in beta)
            for i,a in enumerate(R):
                v = sum(x*(y//3) for x,y in zip(a,beta)) % 3
                k = ((i+j+2)*T(i+j,i) if (i+j) % 2 == 0 else 0)
                assert v == (-1)**(e+1)*k % 3, (P,b,e,j,i,v,k)
    assert all(y[P-2*b:] == x for x,y in zip(*weights))
    return 2*b, 2*b*b


if __name__ == "__main__":
    for P in (3,9,27,81):
        bs = range(1, P//2+1) if P < 81 else (1,10,40)
        totals = tuple(map(sum,zip(*(check(P,b) for b in bs))))
        print("P",P,"sizes",len(bs),"high pairings, Bockstein entries",totals,"PASS")
