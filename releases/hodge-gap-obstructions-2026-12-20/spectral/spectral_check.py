"""Finite precision audit of the local quotient and the norm.
Run python -B spectral_check.py. Uses only the standard library.
"""
from fractions import Fraction as Q
from itertools import permutations
from math import factorial, prod


def check(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def vp(a, p):
    if not a:
        return float("inf")
    s = 0
    while a % p == 0:
        a //= p
        s += 1
    return s


def mat(alpha, sign, p, n):
    # Input list of fractions. Need U modulo p^n and rows/columns 0..n-1.
    mod = p**n
    big = mod*p**vp(factorial(n-1), p)
    coeff = [Q(1)]
    for k in range(p*n-1):
        coeff.append(coeff[-1] * prod((k+a)/(k+1) for a in alpha))
    col = [[0]*n for _ in range(n)]
    for i in range(n):
        for t in range(p):
            k = i*p+t
            frac = coeff[k]/coeff[i]
            u = sign**t*frac.numerator*pow(frac.denominator, -1, big) % big
            for j in range(n):
                col[j][i] = (col[j][i]+u) % big
                u = u*k % big
    result = [[0]*n for _ in range(n)]
    for j, vals in enumerate(col):
        poly = [1]
        for i in range(n):
            d = factorial(i)
            h = p**vp(d,p)
            check(vals[0] % h == 0, "difference precision")
            a = vals[0]//h*pow(d//h,-1,mod) % mod
            for r, c in enumerate(poly):
                result[r][j] = (result[r][j]+a*c) % mod
            poly = [(x-i*y) % mod for x,y in zip([0]+poly,poly+[0])]
            vals = [(y-x) % big for x,y in zip(vals, vals[1:])]
    return result


def product(A, v, mod):
    return [sum(x*y for x,y in zip(row,v)) % mod for row in A]


def char_poly(U, mod):
    # Gaussian block identity, no divisions by p.
    n = len(U)
    B = [1]
    for k in range(n-1,-1,-1):
        H = [1,-U[k][k]]
        v = [row[k] for row in U[k+1:]]
        D = [row[k+1:] for row in U[k+1:]]
        for _ in range(n-k-1):
            H.append(-sum(x*y for x,y in zip(U[k][k+1:],v)) % mod)
            v = product(D,v,mod)
        A = [sum(x*H[i-j] for j,x in enumerate(B[:i+1])) % mod for i in range(len(H))]
        if k == 0:
            return A,B
        B = A


def reduced(A, p, n):
    mod = p**n
    mu = -A[1] % mod
    check(mu % p, "nonordinary")
    for _ in range(n):
        inv = pow(mu, -1, mod)
        t = 0
        for a in reversed(A[1:]):
            t = (t*inv-a) % mod
        mu = t
    C = [1]
    for a in A[1:]:
        C.append((C[-1]*mu+a) % mod)
    check(C[-1] == 0, "unit root")
    return mu, C[:-1]


def polydiv(a, w, mod):
    # w monic, coefficients ordered by increasing degree
    l = list(a)
    d = len(w)-1
    q = [0]*(len(l)-d)
    for i in range(len(l)-1,d-1,-1):
        v = q[i-d] = l[i] % mod
        for j,c in enumerate(w):
            l[i-d+j] = (l[i-d+j]-v*c) % mod
    return q, (l+[0]*d)[:d]


def prepare(b, p, N, m):
    # Get W modulo p^N, using the LEAST degree with nonzero reduction.
    mod = p**N
    W = [0]*m+[1]
    for k in range(1, N):
        q, rem = polydiv(b, W, mod)
        h = p**k
        check(all(x % h == 0 for x in rem), ("lifting",k,W))
        check(q[0] % p, "nonunit quotient")
        delta = []
        q += [0]*m
        for i in range(m):
            d = (rem[i]//h-sum(a*q[i-j] for j,a in enumerate(delta))) * pow(q[0],-1,p) % p
            delta.append(d)
            W[i] += h*d
    quotient, rem = polydiv(b,W,mod)
    check(not any(rem) and quotient[0] % p != 0, ("prepared",rem))
    return W


def norm(eta, W, mod):
    m = len(W)-1
    check(m <= 6, "permutation determinant for small examples only")
    rows = [polydiv([0]*i + eta,W,mod)[1] for i in range(m)]
    return sum((-1)**sum(j<k and a>b for j,a in enumerate(perm) for k,b in enumerate(perm))
               * prod(rows[i][a] for i,a in enumerate(perm)) for perm in permutations(range(m))) % mod


def order(eta, W, p, N, l):
    # Each division by t loses at most l digits.
    if not l:
        return float("inf"), None
    v = list(eta)
    q = 0
    while N >= l:
        a = vp(v[0],p)
        if a < l:
            return q, a
        N -= l
        if not N:
            return q+1, None
        mod = p**N
        z = -v[0]//p**l * pow(W[0]//p**l, -1, mod) % mod
        v = [(x+z*w) % mod for x,w in zip(v[1:],W[1:-1])] + [z]
        q += 1
    return q, None


def audit(label, p, r, P, U, expectation):
    # P = precision of the normalized polynomials. Strict tail bound from h_i.
    n = len(U)
    K = (n-P)//r
    check(K+1 >= r and (K+1)*(K+2)//2-r*(K+1) >= P, "cutoff")
    mod = p**n
    check(all(c % p**i == 0 for i,row in enumerate(U) for c in row), "row divisibility")
    A,B = char_poly(U,mod)
    mu,C = reduced(A,p,n)
    check(all(vp(c,p) >= i*(i+1)//2 for f in (B,C) for i,c in enumerate(f)), "minor bounds")
    b,m = min((vp(t,p)-r*i,i) for i,t in enumerate(B[:K+1]))
    l = -b
    j = next((i for i,c in enumerate(C[:K+1]) if vp(c,p)+l < r*i), float("inf"))
    normB = [t*p**l//p**(r*i) % p**P for i,t in enumerate(B[:K+1])]
    normC = [t*p**l//p**(r*i) % p**P for i,t in enumerate(C[:min(j,K+1)])]
    W = prepare(normB,p,P,m)
    check(vp(W[0],p) == l, "constant")
    eta = polydiv(normC,W,p**P)[1]
    q,a = order(eta,W,p,P,l)
    N = norm(eta,W,p**P)
    if l == 1:
        check(min(P,q) == min(P,vp(N,p)), "norm test")
    if j <= q and j != float("inf"):
        s = j
        exact = vp(C[j],p)
    elif a is not None:
        s = q
        exact = r*q-l+a
    else:
        s, exact = 0, None
    check((s,exact) == expectation, (label,s,exact,expectation))
    run_to = s if s else min(q, (n-1)//r)
    col = [1]+[0]*(n-1)
    for i in range(1,run_to+1):
        prev = col[0]
        col = product(U,col,mod)
        loss = vp((col[0]-mu*prev) % mod,p)
        check((loss >= r*i if i != s else loss == exact), (label,i,loss))
    print(label, "r", r, "l,m", l,m, "j", j, "ord_t", (str(q) if a is not None else ">="+str(q)),
          "norm mod", p**P, N, "first", s if s else "undecided", "v", exact)
    print("  W",W,"eta",eta)
    return l,m,j,q,N


def size(r,P):
    K = r
    while (K+1)*(K+2)//2-r*(K+1) < P:
        K += 1
    return r*K+P


def main():
    P = 8
    a, b, c = (Q(1,2),), (Q(1,3),Q(2,3)), (Q(1,4),Q(3,4))
    families = [
        ("p=5 k=4", 5, 2, a*4+b, 1, (2,3)),
        ("p=5 k=64", 5, 2, a*64+b, 1, (3,5)),
        ("p=5 negative k=25", 5, 2, a*25+b, -1, (3,5)),
        ("p=19 3,3,4", 19, 2, b*2+c, -1, (2,3)),
        ("p=5 k=4", 5, 3, a*4+b, 1, (1,2)),
        ("p=5 CY3", 5, 3, a*2+b, 1, (0,None)),
    ]
    for label,p,r,alpha,sign,expected in families:
        U = mat(alpha,sign,p,size(r,P))
        audit(label,p,r,P,U,expected)
    p,r = 5,3
    n = size(r,P)
    U = [[0]*n for _ in range(n)]
    U[0][:2] = [1,1]
    U[1][0] = p
    audit("synthetic nonintegral",p,r,P,U,(1,1))
    U[1][:2] = [p**3,p**2]
    U[2][2] = p**3
    audit("synthetic Eisenstein + boundary",p,r,P,U,(2,5))
    U = [[0]*n for _ in range(n)]
    U[0][:2] = [1,1]
    U[1][:2] = [p**2,p**2]
    U[2][2] = p**2
    U[3][3] = p**3
    l,m,j,q,N = audit("synthetic repeated roots + boundary",p,r,P,U,(1,2))
    check((l,m,q,N) == (2,2,1,0), "zero divisor")
    print("All checks passed.")


if __name__ == "__main__":
    main()
