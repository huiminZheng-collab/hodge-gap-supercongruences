"""Direct checks of the pairing, its digit formula and the flag condition.
Python 3.10+, standard library only. Run with python -B kernel.py.
"""
from math import comb, factorial, gcd, prod
from fractions import Fraction as R
from itertools import combinations


def require(ok, *details):
    if not ok:
        raise ArithmeticError(details)


def vp(a, p):
    if not a:
        return 10**6
    s = 0
    while not a % p:
        a //= p
        s += 1
    return s


def reduce_num(a, m):
    return a.numerator * pow(a.denominator, -1, m) % m


def mul(a, b):
    v = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            v[i+j] += x*y
    return v


def times(A, B, m):
    return [[sum(x*y for x, y in zip(a, b)) % m for b in zip(*B)] for a in A]


def Qpoly(alpha):
    Q = [1]
    for a in alpha:
        Q = mul(Q, [a, 1])
    return Q


def kernel(Q):
    w = len(Q) - 2
    C = [[-sum(Q[j+k+1] * (-1)**k * comb(k, i)
               for k in range(i, w-j+1)) if i+j<w else 0 for j in range(w)] for i in range(w)]
    s = (-1)**(w+1)
    for i in range(w):
        require(C[i][w-1-i] == (-1)**i * (i+1-R(w+1, 2)), 'diagonal')
        for j in range(w):
            require(C[i][j] == -s*C[j][i], 'transpose')
    # Verify the entire rational identity, not just the outer diagonal.
    for x in range(1, w+3):
        for y in range(w+2):
            val = lambda z: sum(t*z**i for i, t in enumerate(Q))
            lhs = sum(C[i][j]*x**i*y**j for i in range(w) for j in range(w))
            rhs = R(y**(w+1)-s*x**(w+1), x+y) - (val(y)-s*val(x))/(x+y+1)
            require(lhs == rhs, 'kernel', x, y)
    return C


def digit(alpha, p, n):
    # Exact coefficients at n integer nodes. Only their reduced ratios
    # need to be kept to a guard of v_p((n-1)!) extra digits.
    w = len(alpha)-1
    m = p**n
    g = m * p**vp(factorial(n-1), p)
    c = [R(1)]
    for i in range(n*p-1):
        c.append(c[-1] * prod((a+i)/(i+1) for a in alpha))
    vals = [[0]*n for _ in range(w)]
    for i in range(n):
        weights = [reduce_num(c[k]/c[i], g) for k in range(p*i, p*i+p)]
        for j in range(w):
            vals[j][i] = sum(t*(p*i+b)**j for b, t in enumerate(weights)) % g
    U = [[0]*w for _ in range(n)]
    basis = [1]
    for k in range(n):
        for j in range(w):
            f = reduce_num(R(vals[j][0], factorial(k)), m)
            for i, t in enumerate(basis):
                U[i][j] = (U[i][j]+t*f) % m
            vals[j] = [(y-x) % g for x, y in zip(vals[j], vals[j][1:])]
        basis = mul(basis, [-k, 1])
    require(all(x % p**i == 0 for i, row in enumerate(U) for x in row), 'row')
    return U


def compressed(U, Q, m):
    w = len(Q)-2
    A = [[R(x) for x in row] for row in U]
    for i in range(len(U)-1, w-1, -1):
        a = i-w
        t = mul(Q, [comb(a,k) for k in range(a+1)])
        require(t.pop() == 1 and t[i] == a+R(w+1, 2), 'degree')
        for k in range(i):
            if t[k]:
                f = t[k]/t[i]
                for j in range(w):
                    A[k][j] -= f*A[i][j]
    return [[reduce_num(t, m) for t in row] for row in A[:w]]


def finite_formula(alpha, Q, p):
    # Divide D by X^p-X recursively to obtain sum_l X^l H_l(t).
    d = len(alpha)
    w = d-1
    D = [1]
    for a in alpha:
        for i in range(1, reduce_num(a-1, p)+1):
            D = [x % p for x in mul(D, [1, pow(i, -1, p)])]
    H = []
    while D:
        div = [0] * (len(D)-p)
        for i in range(len(D)-1, p-1, -1):
            div[i-p] = D[i]
            D[i-p+1] = (D[i-p+1]+D[i]) % p
        H.append(D[:p])
        D = div
    # Synthetic division of the numerator in t by t+y^p-y.
    q = [reduce_num(a, p) for a in Q]
    K = [0]
    out = [[0]*w for _ in range(w)]
    for k in range(len(H)-1, -1, -1):
        cy = [(-1)**l * c for l, c in enumerate(H[k])]
        cb = [sum(cy[l]*comb(l, j) for l in range(j, len(cy))) for j in range(len(cy))]
        N = mul(q, cb)
        for j, v in enumerate(cy):
            N[d+j] -= v
        row = N+[0]*max(0, len(K)+p-len(N))
        for j, v in enumerate(K):
            row[j+1] += v
            row[j+p] -= v
        K = [x % p for x in row]
        require(not any(K[w:]), 'y-degree')
        K = K[:w]
        if not k:
            require(not any(K), 'exact division')
            break
        l = k-1
        c = R((-1)**l)
        for n, i in enumerate(range(l, w, p-1)):
            out[i] = [(x+reduce_num(c,p)*y) % p for x,y in zip(out[i], K)]
            c *= (R(d,2)-l+n)/(n+1)
    return out


def normalize(B, C, d, p):
    # Work on the exact triangular columns and solve in descending order.
    g = (d-1)//2
    F = d-2
    n = p-1
    t = F-n
    J = list(range(g))+list(range(F-g+1, F+1))
    E = {j: [R(i == j) if j < g else R(C[i][F-j]) for i in range(F+1)]
         for j in J}
    A = {i: [] for i in J}
    for j in J:
        v = [sum(x*y for x, y in zip(row, E[j])) for row in B]
        for i in reversed(J):
            x = v[i]/E[i][i]
            A[i].append(reduce_num(x/p**i, p*p))
            for k in range(i+1):
                v[k] -= x*E[i][k]
    if d % 2:
        require(any(x % p for x in A[(t-1)//2]), 'exceptional row')
    M = []
    for i in J:
        row = A[i].copy()
        if i >= g:
            if i >= n:
                row = [x-(-1)**(i-n+1)*y for x, y in zip(row, A[i-n])]
            require(all(x % p == 0 for x in row), 'paired row', i)
            row = [x//p for x in row]
        M.append([x % p for x in row])
    # Check the normalized determinant is a unit.
    for j in range(len(M)):
        pivot = next((i for i in range(j, len(M)) if M[i][j]), None)
        require(pivot is not None, 'normalized rank', j)
        M[j], M[pivot] = M[pivot], M[j]
        for k in range(j+1, len(M)):
            x = M[k][j]*pow(M[j][j], -1, p)
            M[k] = [(a-x*b) % p for a, b in zip(M[k], M[j])]


def flags():
    """Check every eligible I and S, with the maximal possible set of moves."""
    total = interior = terms = tight = edge = 0
    pairs = [(p,d) for p in (5,7) for d in range(p+3,2*p)]
    pairs += [(11,d) for d in (16,18,19)]
    for p, d in pairs:
        n, F = p-1, d-2
        t, g, e = F-n, (d-1)//2, d//2
        J = list(range(g))+list(range(F-g+1,F+1))
        h = lambda j: j+int(j>=e)
        for mask in range(1 << (g-2)):
            low = [0]+[j+2 for j in range(g-2) if mask >> j & 1]
            I = low+[F-j for j in low[::-1]]
            if any((k in I) != (t-k in I) for k in range(t+1)):
                continue
            require(all((k in I) == (n+k in I) for k in range(t+1)), 'pivots')
            require(all(h(j)+h(F-j) == d-1 for j in I), 'dual')
            r = I[1]
            require(r <= t < g and t < n, 'range')
            total += 1
            interior += r < t
            wt = sum(map(h,I))
            for S in combinations(J, len(I)):
                if any(x > y for x, y in zip(S, I)):
                    continue
                W = {k for k in range(t+1) if k in S and n+k not in S}
                loss = wt-sum(map(h,S))
                terms += 1
                require(loss >= len(W), 'weights')
                if loss > len(W):
                    continue
                tight += 1
                require(S[1] >= r-1, 'low row')
                if S[1] != r-1:
                    continue
                j0 = n+r-1
                require(j0 not in S and j0 not in I and r-1 in W, 'move')
                require(sum(x<j0 for x in S) == sum(x<j0 for x in I), 'cut')
                edge += 1
    print('flags', total, 'interior', interior, 'terms', terms, 'tight', tight, 'edge', edge)


def test(p, D):
    alpha = [R(a, m) for m in D for a in range(1,m) if gcd(a,m)==1]
    d = len(alpha)
    w = d-1
    n = 2*(w+12)
    require(p**(n//2-w-4) > 2*n, 'precision')
    m = p**(w+4)
    Q = Qpoly(alpha)
    raw = kernel(Q)
    C = [[reduce_num(t, m) for t in row] for row in raw]
    U = digit(alpha, p, n)
    B = compressed(U, Q, m)
    BC = times(B, C, m)
    F = times(BC, list(zip(*B)), m)
    require(all((F[i][j]-p**w*C[i][j]) % m == 0
                for i in range(w) for j in range(w)), 'similitude')
    H = finite_formula(alpha, Q, p)
    J = times([[v//p**i for v in U[i]] for i in range(w)], C, p)
    require(H == J, 'finite-field formula', p, D)
    # A direct independent denominator guard for the final projection.
    t = max(sum(vp(d+2*l, p) for l in range(k+1))-k for k in range(n-w))
    require(t <= 4, 'denominator')
    for j in range(t, (d-1)//2):
        i = w-1-j
        require(all((a-p**i*b) % p**(i+1) == 0
                    for a, b in zip(BC[i], H[i])), 'flag')
    failures = [j for j in range((d-1)//2) if any(x % p**(w-j) for x in BC[w-1-j])]
    band = p+3 <= d < 2*p
    if band:
        normalize(B, raw, d, p)
    print(f'p={p} d={d} orbit={D} precision={w+4} low_defects={failures} band={int(band)}')


if __name__ == '__main__':
    cases = [
        (3, (2,4)), (3, (2,2,4)), (3, (2,2,2,4)), (3, (2,2,2,2,4)),
        (5, (2,3)), (5, (2,2,3)), (5, (2,2,2,3)), (5, (2,)*6),
        (5, (2,3,3,4)), (5, (2,2,3,3,4)), (5, (2,3,3,4,4)),
        (7, (2,)*8), (7, (2,)*7+(3,)), (7, (2,)*8+(3,)),
        (3, (2,)*10+(4,)), (3, (2,)*11+(4,)), (5, (2,)*12+(3,)),
        (7, (2,)*13+(3,)), (13, (2,2,2,2,4)),
        (7, (2,)*9+(3,)), (7, (2,)*10+(3,)), (7, (2,)*11+(3,)),
        (11, (2,)*12+(3,)), (11, (2,)*13+(3,)), (11, (2,)*15+(3,))]
    for p, D in cases:
        test(p, D)
    print('checked', len(cases))
    flags()
