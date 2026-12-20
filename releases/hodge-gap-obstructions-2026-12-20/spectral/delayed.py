"""Mixed family at 5. Standard library, integer arithmetic only.
Run python -B delayed.py. No import of any project implementation.
"""
from math import comb, factorial

P = 5


def check(ok, data):
    if not ok:
        raise ArithmeticError(data)


def ord5(x):
    if x == 0:
        return float("inf")
    i = 0
    while x % P == 0:
        i += 1
        x //= P
    return i


def matrix(k, prec, tau):
    # alpha=(1/3,2/3,(1/2)^k), U in rows 0..prec, mod p^(prec+1).
    # Use A_n=(binom(2n,n)/4^n)^k * (3n)!/(n!^3*27^n).
    N = prec + 1
    mod = P**N
    big = mod * P**ord5(factorial(N-1))
    parts = []
    for n in range(P*N):
        h = comb(2*n, n)
        b = h * comb(3*n, n)
        u, v = ord5(h), ord5(b)
        parts.append((k*u+v, pow((h//P**u)*pow(4,-n,big), k, big)
                      * (b//P**v) * pow(27,-n,big) % big))
    values = [[0]*N for _ in range(N)]
    for i in range(N):
        a, z = parts[i]
        for t in range(P):
            m = P*i+t
            b, w = parts[m]
            check(b >= a, (k, i, t))
            c = tau**t * pow(P, b-a, big) * w * pow(z, -1, big) % big
            for j in range(N):
                values[j][i] = (values[j][i]+c) % big
                c = c*m % big
    # Newton interpolation on 0,...,N-1. Loss <= ord5((N-1)!).
    U = [[0]*N for _ in range(N)]
    for j, v in enumerate(values):
        poly = [1]
        for i in range(N):
            q = factorial(i)
            w = P**ord5(q)
            check(v[0] % w == 0, ("Newton", i, j))
            a = (v[0]//w)*pow(q//w, -1, mod) % mod
            for r, c in enumerate(poly):
                U[r][j] = (U[r][j]+a*c) % mod
            v = [(y-x) % big for x, y in zip(v, v[1:])]
            poly = [(x-i*y) % mod for x, y in zip([0]+poly, poly+[0])]
    check(all(t % P**i == 0 for i, row in enumerate(U) for t in row), "row")
    return U


def mult(A, B, mod):
    cols = list(zip(*B))
    return [[sum(a*b for a, b in zip(row, col)) % mod for col in cols] for row in A]


def power(A, n, mod):
    x = [[int(i == j) for i in range(len(A))] for j in range(len(A))]
    while n:
        if n % 2:
            x = mult(x, A, mod)
        n //= 2
        A = mult(A, A, mod)
    return x


def scalar(k, prec, tau):
    mod = P**prec
    U = matrix(k, prec, tau)
    a, c, b, d = U[0][0] % P, U[0][1] % P, U[1][0]//P % P, U[1][1]//P % P
    check((a,c,b,d) == ((4,3,0,2) if tau == 1 else (2,1,0,1)), (k,a,c,b,d))
    Y = [[u//P for u in row[1:]] for row in U[1:]]
    y = [[row[0]//P] for row in U[1:]]
    e = power(Y, 4 * P**(prec-1), mod)
    check(mult(e, e, mod) == e, ("projector", k))
    return mult([U[0][1:]], mult(e, y, mod), mod)[0][0]


def layers(k, prec, n, tau):
    mod = P**prec
    U = matrix(k, prec-1, tau)
    col = [[1]]+[[0] for _ in range(prec-1)]
    fs = [1]
    for _ in range(n):
        col = mult(U, col, mod)
        fs.append(col[0][0])
    return fs


def direct(k, prec, n, tau):
    # Separate Pochhammer recurrence for first n layers up to 5^n terms.
    # No interpolation, eigenvalues or factorial identity.
    mod = P**prec
    unit, val, s = 1, 0, 0
    fs = []
    for i in range(P**n):
        s = (s + tau**(i%2) * unit * pow(P, val, mod)) % mod
        if i+1 == P**len(fs):
            fs.append(s)
        for num, den, mult in ((2*i+1, 2*i+2, k), (3*i+1, 3*i+3, 1), (3*i+2, 3*i+3, 1)):
            x, y = ord5(num), ord5(den)
            val += mult * (x-y)
            unit = unit * pow((num//P**x) * pow(den//P**y,-1,mod), mult, mod) % mod
        check(val >= 0, (i,k,val))
    return fs


def test(k, prec, n, tau):
    mod = P**prec
    x = scalar(k, prec, tau)
    d = ord5(x)
    fs = layers(k, prec, n+1, tau)
    f0 = direct(k, prec, min(n+1, 6), tau)
    check(fs[:len(f0)] == f0, ("direct mismatch", k, fs, f0))
    ds = [(fs[i+1]*fs[i-1]-fs[i]**2) % mod for i in range(1, n+1)]
    vals = [min(ord5(v), prec) for v in ds]
    for i, v in enumerate(vals, 1):
        if d >= i:
            check(v >= min(2*i,prec), ("early", k, i, vals))
        else:
            check(v == min(i+d,prec), ("late", k, i, vals))
            check((ds[i-1]-P**i * (8 if tau == 1 else 2)**(i-1) * x) % P**min(prec,i+d+1) == 0,
                  ("residue", k, i, ds[i-1]))
    print("k", k, "x", x, "v5", d, "first loss", d+1, "delta valuations", *vals)
    if d < 5:
        print("  direct F_0..F_{} mod {}:".format(len(f0)-1,mod), *f0)
        print("  direct delta at first loss mod 5^(2s):", ds[d] % P**(2*d+2))


def run(tau):
    prec = 14
    print("p=5 tau",tau,"alpha=1/3,2/3,(1/2)^k. Precision",prec)
    k, slope = (4,3) if tau == 1 else (5,1)
    for L in range(1, 9):
        while k < L+2:
            k += 4*P**L
        candidates = [k+4*h*P**L for h in range(P)]
        v = [scalar(n, L+1, tau) for n in candidates]
        digits = [x//P**L for x in v]
        check(all(x % P**L == 0 for x in v), ("precision", k, v))
        check(digits == [(digits[0]+slope*h) % P for h in range(P)], ("lift", k, v))
        print("at digit", L, "base", k, "x digits", *digits)
        test(candidates[0 if digits[0] else 1], prec, 9, tau)
        k = candidates[digits.index(0)]
    print("All checks passed.")


if __name__ == "__main__":
    run(1)
    run(-1)
