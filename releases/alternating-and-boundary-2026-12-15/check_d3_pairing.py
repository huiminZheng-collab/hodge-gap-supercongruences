"""Independent tests of d3-pairing.md.  Python 3.9+, standard library only.

Recover the digit map by rational interpolation, divide by the difference
operator and compare with direct p-free finite sums.  Here b = 16*e.
"""
from fractions import Fraction as Q
from math import comb, factorial, isqrt

PRIMES = (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 41)
L, PREC = 12, 36


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def strip(x, p):
    check(x != 0, ("zero", p))
    v = 0
    while x % p == 0:
        x //= p
        v += 1
    return v, x


def polynomial(f, x, M):
    z = 0
    for c in reversed(f):
        z = (z*x+c) % M
    return z


def interpolate(values, M):
    # Newton interpolation over Q.  The unobserved tail of the series
    # reduces modulo the monic falling factorial, so it costs no digits.
    f, basis = [0]*L, [1]
    for i in range(L):
        c = values[0] / factorial(i)
        u = c.numerator * pow(c.denominator, -1, M) % M
        for j, b in enumerate(basis):
            f[j] = (f[j]+u*b) % M
        values = [y-x for x, y in zip(values, values[1:])]
        basis = [a-i*b for a, b in zip([0]+basis, basis+[0])]
    return f


def digit_columns(p, M):
    # For k >= 0, (U g)(k) is a ratio of two ordinary finite sums
    # (with the denominator consisting of the single term a_k).
    a = [Q(1)]
    for k in range(1, p*L):
        a.append(-a[-1]*Q(2*k-1, 2*k)**3)
    u0 = interpolate([a[p*k]/a[k] for k in range(L)], M)
    result = []
    for g in (lambda k: 1, lambda k: 32*k*k+16*k+3, lambda k: 4*k+1):
        values = [sum(a[j]*g(j) for j in range(p*k, p*(k+1))) / a[k]
                  for k in range(L)]
        f = interpolate(values, M)
        check(all(c % p**j == 0 for j, c in enumerate(f)), (p, "U"))
        h, inv2 = [0]*(L-3), pow(2, -1, M)
        for j in range(L-4, -1, -1):
            c = h[j] = f[j+3]*inv2 % M
            # T z^j = z^(j+3) + (z+1/2)^3 (z+1)^j
            f[j+3] = (f[j+3]-c) % M
            for r in range(4):
                v = c*comb(3, r)*pow(inv2, 3-r, M)
                for s in range(j+1):
                    f[r+s] = (f[r+s]-v*comb(j, s)) % M
        check(not any(f[3:]), (p, "division"))
        check(all(c % p**(3+j) == 0 for j, c in enumerate(h)), (p, "h"))
        b = f[2]*pow(32, -1, M) % M
        o = (f[1]-16*b)*pow(4, -1, M) % M
        result.append((((f[0]-3*b-o) % M, b, o), h))
    return u0, result


def trace(p):
    # Jacobi sum character orthogonality imposes x*y*z = -1.
    phi = [0]+[1 if pow(x, (p-1)//2, p) == 1 else -1 for x in range(1, p)]
    return sum(phi[1-x]*phi[1-y]*phi[(1+pow(x*y, -1, p)) % p]
               for x in range(1, p) for y in range(1, p))


def direct(p, P, stops):
    # Prefix sums S_m(1), S_m(o) modulo P, v_p(a_m) and the unit of a_m.
    out = {}
    unit, val, plain, odd = 1, 0, 0, 0
    for k in range(max(stops)+1):
        if k:
            s, num = strip(2*k-1, p)
            t, den = strip(2*k, p)
            val += s-t
            unit = -unit*pow(num*pow(den, -1, P), 3, P) % P
        if k in stops:
            out[k] = (plain, odd, 3*val, unit)
        term = unit*p**(3*val)
        plain = (plain + term) % P
        odd = (odd + (4*k+1)*term) % P
    return out


def run(p):
    M, P = p**L, p**PREC
    eps, split = (-1)**((p-1)//2), p % 8 in (1, 3)
    u0, ((one, h1), (b, hb), (o, ho)) = digit_columns(p, M)
    check(o == (0, 0, eps*p % M), (p, "odd", o))
    if split:
        a = next(x for x in range(1, isqrt(p)+1)
                 if x*x+2*isqrt((p-x*x)//2)**2 == p)
        t = eps*(4*a*a-2*p)
        c = t
        for _ in range(PREC):
            c = (t-p*p*pow(c, -1, P)) % P
        check(one == (c % M, 0, 0) and b == (0, (t-c) % M, 0),
              (p, "split", one, b))
        step, shift, h = p, 3, lambda x: polynomial(h1, x, M)
    else:
        y = one[1]
        check(one == (0, y, 0) and b == (b[0], 0, 0) and y*b[0] % M == p*p
              and strip(y, p)[0] == 2, (p, "inert", one, b))
        c, step, shift = p*p, p*p, 5
        h = lambda x: (y*polynomial(hb, x, M) +
                       p**3*polynomial(u0, x, M)*polynomial(h1, p*x, M)) % M
    tr = trace(p)
    check((one[0]+b[1]+o[2]-tr) % M == 0, (p, "trace"))
    base = set(range(1, 10)) | {(p+1)//2, p, p+2, 2*p-1, 2*p, 3*p}
    if p <= 11:
        base |= {p*p-1, p*p, 2*p*p-1}
    if p == 3:
        base |= {27, 53, 81}
    tests = [(m, half) for m in sorted(base) for half in range(1+m % 2)]
    stops = {0}
    for m, half in tests:
        stops.add((m-1)//2 if half else m)
        stops.update((u*m+1)//2 if half else u*m for u in {1, p, step})
    sums = direct(p, P, stops)
    for m, half in tests:
        at = lambda u: sums[(u*m+1)//2 if half else u*m]
        _, _, v, unit = sums[(m-1)//2 if half else m]
        w, d = strip(m, p)
        loss = v+3*w
        check(loss+L <= PREC, (p, m, "precision"))
        z = -m*pow(2, -1, M) % M if half else m
        for j, u, lam, exp, val in ((0, step, c, shift, h(z)),
                                    (1, p, eps*p, 3, polynomial(ho, z, M))):
            defect = (at(u)[j]-lam*at(1)[j]) % P
            check(defect % p**(loss+exp) == 0, (p, m, half, j, "valuation"))
            factor = -unit*d**3 if not half else (-1)**(j+1)*unit*d**3*pow(8, -1, M)
            got = (defect//p**loss)*pow(factor, -1, M) % M
            check(got == val, (p, m, half, j, "boundary", got, val))
        if not split and m in {1, p, p*p}:
            r = strip(m, p)[0]
            check(strip(at(step)[0], p)[0] == (r+2)+(r % 2), (p, m, half, "order"))
    print("D3", p, "split" if split else "inert", tr, len(tests),
          strip(h(1), p)[0], h(1)//p**shift % p, ho[0]//p**3 % p, sep=",")
    return len(tests)


if __name__ == "__main__":
    print("tag,p,type,trace,endpoints,v_h1,lead_plain,lead_odd")
    count = sum(run(p) for p in PRIMES)
    print("D3_OK", len(PRIMES), count, 2*count, sep=",")
