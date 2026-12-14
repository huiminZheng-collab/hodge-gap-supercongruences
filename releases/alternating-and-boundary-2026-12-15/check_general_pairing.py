"""Check general-pairing.md.  Python >=3.9, no files or external modules."""
from fractions import Fraction as Q
from math import comb, factorial, isqrt


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def matmul(A, B, M):
    return [[sum(u*v for u, v in zip(a, b)) % M for b in zip(*B)] for a in A]


def dual(d, t, M):
    # Coefficients of P(X,Y)-t*P(X+1/2,Y+1/2).
    B = [[0]*d for _ in range(d)]
    for k in range(d):
        j = d-1-k
        B[j][k] += (-1)**k
        for a in range(j+1):
            for b in range(k+1):
                B[a][b] -= t*(-1)**k*comb(j, a)*comb(k, b)*pow(2, a+b+1-d, M)
    return B


def pairing(p, d, t, L=11):
    M, s = p**L, t**p
    alpha = [Q(1)]
    for j in range(1, L*p):
        alpha.append(alpha[-1]*Q(2*j-1, 2*j))
    rows = [[t**i*(alpha[p*k+i]/alpha[k])**d for i in range(p)] for k in range(L)]
    cols = []
    for b in range(d):
        vals = [sum(x*(p*k+i)**b for i, x in enumerate(row)) for k, row in enumerate(rows)]
        # Exact rational interpolation, then reduction modulo p^L.
        f, basis = [0]*L, [1]
        for j in range(L):
            q = vals[0]/factorial(j)
            z = q.numerator*pow(q.denominator, -1, M) % M
            for i, c in enumerate(basis):
                f[i] = (f[i]+c*z) % M
            vals = [y-x for x, y in zip(vals, vals[1:])]
            basis = [x-j*y for x, y in zip([0]+basis, basis+[0])]
        for j in range(L-d-1, -1, -1):
            a = f[j+d]*pow(1-s, -1, M) % M
            f[j+d] -= a
            for r in range(d+1):
                c = a*s*comb(d, r)*pow(2, r-d, M)
                for i in range(j+1):
                    f[r+i] = (f[r+i]+c*comb(j, i)) % M
        check(not any(f[d:]), (p, d, t, "division"))
        cols.append(f[:d])
    Phi = list(zip(*cols))
    left = matmul(matmul(Phi, dual(d, t, M), M), cols, M)
    right = [[v*p**(d-1) % M for v in r] for r in dual(d, s, M)]
    check(left == right, (p, d, t, "pairing"))
    return Phi


def traces(p):
    # Sum over five factors by multiplicative convolution in F_p and F_{p^2}.
    phi = [0]+[1 if pow(i, (p-1)//2, p) == 1 else -1 for i in range(1, p)]
    D = phi.index(-1)
    H, C = {1: 1}, {(1, 0): 1}
    for _ in range(5):
        h, c = {}, {}
        for x, v in H.items():
            for y in range(1, p):
                k = x*y % p
                h[k] = h.get(k, 0)+v*phi[1-y]
        for (x, y), v in C.items():
            for b in range(p):
                a = (p+1)//2
                k = ((a*x+b*y*D) % p, (a*y+b*x) % p)
                c[k] = c.get(k, 0)+v
        H, C = h, c
    return H[p-1], sum(phi[x]*v for (x, y), v in C.items() if y == 0)


def unit(x, p):
    check(x != 0, (p, "zero residue"))
    v = 0
    while x % p == 0:
        x //= p
        v += 1
    return v, x


def weighted(p):
    M = p**36
    H, C = traces(p)
    check(H % 2 == C % 2 == 1, (p, "parity"))
    tau = (H-C)//2
    if p % 4 == 1:
        a = next(j for j in range(1, isqrt(p)+1, 2) if j*j+isqrt(p-j*j)**2 == p)
        check(tau == p*(4*a*a-2*p), (p, "CM"))
        u = tau//p
        for _ in range(20):
            u = (tau//p-p*p*pow(u, -1, M)) % M
        step, lam, E = p, p*u, 5
    else:
        check(tau == 0, (p, "swap"))
        step, lam, E = p*p, p**4, 8
    base = {1, 2, 3, 5, (p+1)//2, p, 2*p-1}
    if p <= 11:
        base |= {p*p, 2*p*p-1}
    tests = [(m, h) for m in sorted(base) for h in range(1+m % 2)]
    stops = {(p+1)//2}
    for m, h in tests:
        stops.update({(m-1)//2, (m+1)//2, m, step*m, (step*m+1)//2})
    S, v, u, out = 0, 0, 1, {}
    for k in range(max(stops)+1):
        if k:
            i, r = unit(2*k-1, p)
            j, s = unit(2*k, p)
            u = -u*pow(r*pow(s, -1, M), 5, M) % M
            v += 5*(i-j)
        if k in stops:
            out[k] = S, u, v
        S = (S+(4*k+1)*u*p**v) % M
    check(unit(out[(p+1)//2][0], p)[0] == (1 if p % 4 == 1 else 3), (p, "initial"))
    leads = set()
    for m, h in tests:
        ix = lambda x: (x+1)//2 if h else x
        _, u, v = out[ix(m)-h]
        r, w = unit(m, p)
        loss = E+v+5*r
        D = (out[ix(step*m)][0]-lam*out[ix(m)][0]) % M
        check(loss < 36 and D % p**loss == 0, (p, m, h, "bound"))
        leads.add((32 if h else -1)*(D//p**loss)*pow(u*w**5, -1, p) % p)
    check(len(leads) == 1, (p, "leading digit"))
    print("D5", p, H, C, tau, E, leads.pop(), len(tests), sep=",")
    return len(tests)


if __name__ == "__main__":
    cases = [(p, d, t) for p in (3, 5, 7) for d in range(1, 9) for t in (-1, 2)]
    for case in cases:
        pairing(*case)
    primes = (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41)
    print("tag,p,H,C,tau,E,lead,endpoints")
    count = sum(weighted(p) for p in primes)
    print("PAIRING_OK", len(cases), len(primes), count, sep=",")
