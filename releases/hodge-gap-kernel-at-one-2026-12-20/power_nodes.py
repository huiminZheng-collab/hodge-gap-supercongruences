"""Independent integer-point check of all six prime-power exceptions."""
from fractions import Fraction as Q
from math import comb, factorial
from pathlib import Path


def need(x, *why):
    if not x:
        raise ArithmeticError(why)


def unit(a, p):
    v = 0
    need(a != 0)
    while a % p == 0:
        a //= p
        v += 1
    return v, a


def interpolate(values, p, mod, guard):
    # Newton coefficients with exact guard digits, monic falling polynomials.
    n = len(values)
    out = [0]*n
    basis = [1]
    for i in range(n):
        v, a = unit(factorial(i), p)
        need(values[0] % (p**v) == 0)
        c = (values[0]//p**v)*pow(a, -1, mod) % mod
        for j, t in enumerate(basis):
            out[j] = (out[j]+c*t) % mod
        values = [(y-x) % guard for x, y in zip(values, values[1:])]
        basis = [(x-i*y) % mod for x, y in zip([0]+basis, basis+[0])]
    return out


def reduce(x, mod):
    return x.numerator*pow(x.denominator, -1, mod) % mod


def check(p, k, m):
    d = p**k
    w = d-1
    n, L = w+9, 9
    mod = p**n
    guard = mod*p**unit(factorial(n-1), p)[0]
    # Track A_j by its valuation and its unit, directly at integral arguments.
    a, b = 0, 1
    seq = [(a, b)]
    for j in range(n*p-1):
        x, u = unit(2*j+1, p)
        y, v = unit(2*j+2, p)
        z, s = unit((j*m+1)*(j*m+m-1), p)
        t, r = unit((m*(j+1))**2, p)
        a += (x-y)*(d-2)+z-t
        b *= pow(u*pow(v, -1, guard), d-2, guard)*s*pow(r, -1, guard)
        b %= guard
        seq.append((a, b))
    weights = []
    for j, (a,b) in enumerate(seq[:n]):
        row = seq[j*p:(j+1)*p]
        need(all(x >= a for x,y in row))
        inv = pow(b, -1, guard)
        weights.append([p**(x-a)*y*inv % guard for x,y in row])
    raw = interpolate([sum(row) % guard for row in weights], p, mod, guard)
    need(raw[0] % p and all(x % p**i == 0 for i,x in enumerate(raw)))
    # L rows suffice for the normalized unit functional modulo p^L.
    M = []
    for j in range(L):
        v = [sum(y*(p*i+t)**j for t,y in enumerate(row)) % guard
             for i,row in enumerate(weights[:L])]
        M.append(interpolate(v, p, p**L, guard))
    ell = [1]+[0]*(L-1)
    for _ in range(L):
        ell = [sum(a*b for a,b in zip(ell,row)) % p**L for row in M]
    c = ell[1]*pow(ell[0], -1, p**L) % p**L
    # Q(z) by linear factors. Descend only to the two rows of interest.
    poly = [Q(1)]
    for a in [Q(1,2)]*(d-2)+[Q(1,m),Q(m-1,m)]:
        poly = [x+a*y for x,y in zip([0]+poly, poly+[0])]
    u = [Q(x) for x in raw]
    for i in range(n-1,w-1,-1):
        j = i-w
        a = u[i]/(Q(d,2)+j)
        for l in range(w-2,i+1):
            u[l] -= a*sum(poly[l-t]*comb(j,t) for t in range(j+1) if 0<=l-t<=d)
        need(u[i] == 0)
    need(u[w-1].denominator % p and u[w-1].numerator % p**(w-2) == 0)
    delta = Q(d,2)
    v = (1-delta)*u[w-2]-(delta-1-poly[d-2]+(delta-2)*c)*u[w-1]
    residue = reduce(v/p**(w-2), p**3)
    need(residue, p,k,m)
    return c % (p*p), residue, w-2+unit(residue,p)[0]


def run():
    lines = (Path(__file__).resolve().parent/'power_family.txt').read_text(encoding='utf-8-sig')
    rows = [tuple(map(int,s.split())) for s in lines.splitlines() if s and s[0].isdigit()]
    need(sorted(x[:3] for x in rows) == sorted((p,k,m) for p,m in [(5,3),(5,4),(7,3)] for k in (2,3)))
    print("p d m lambda_z_mod_p2 E_scaled_mod_p3 valuation")
    for p,k,m,_,_,_,z,_,v in rows:
        a,b,c = check(p,k,m)
        need((a,b)==(z,v),p,k,m)
        print(p,p**k,m,a,b,c,flush=True)


if __name__ == '__main__':
    run()
