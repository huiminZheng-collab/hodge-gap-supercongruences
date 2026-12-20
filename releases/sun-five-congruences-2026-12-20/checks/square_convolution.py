"""Independent check via the lower triangle of a 2F1 square.

No recurrence for G_n, truncated-binomial weights, or digit operator.
Run with Python 3.8+ from any directory. No third-party packages.
"""

from math import isqrt


def strip(x, p):
    v = 0
    while x % p == 0:
        x //= p
        v += 1
    return x, v


def valuation(x, p, h):
    x %= p ** h
    return strip(x, p)[1] if x else h


def centers(p, levels, h):
    """Yield B_s, L_s mod p^h via (1/4,3/4) and (1/4,1/2,3/4)."""
    mod = p**h
    half = pow(32, -1, mod)
    powers = [p**i for i in range(h)] + [0]
    partial = [1]
    vq = vc = 0
    uq = uc = B = 1
    for level in range(1, levels+1):
        size = p**level
        for n in range(len(partial), size):
            a, va = strip(4*n-3, p)
            b, vb = strip(4*n-1, p)
            c, vd = strip(2*n-1, p)
            d, vn = strip(n, p)
            inv = pow(d, -1, mod)
            common = a*b*half*inv*inv % mod
            uq, vq = uq*common % mod, vq+va+vb-2*vn
            uc, vc = uc*common*c*inv % mod, vc+va+vb+vd-3*vn
            if min(vq, vc) < 0:
                raise ArithmeticError((p, n))
            partial.append((partial[-1]+uq*powers[min(h,vq)]) % mod)
            B = (B+uc*powers[min(h,vc)]) % mod
        L = (partial[-1]+sum((partial[i]-partial[i-1])*partial[size-1-i]
                             for i in range(1, size))) % mod
        yield B, L


def check(p, levels):
    h = levels+6
    ordinary = p % 8 in (1, 3)
    lam = None
    d_val, quotient_val = [], []
    B0 = L0 = 1
    for s, (B, L) in enumerate(centers(p, levels, h), 1):
        D = L-B
        if s == 1:
            B1, D1 = B, D
            delta = D1//p**3 % p
        if s == 2 and not ordinary:
            lam = B//p**2 % p
        d_val.append(valuation(D, p, h))
        if d_val[-1] < 3 or (D-pow(B1, s-1, p**5)*D1) % p**5:
            raise ArithmeticError(('D', p, s))
        if ordinary:
            if (L*B) % p == 0:
                raise ArithmeticError(('unit', p, s))
            if s > 1:
                quotient_val.append(valuation(L*B0-B*L0, p, h))
                if quotient_val[-1] < s+3:
                    raise ArithmeticError(('quotient', p, s))
        else:
            floor = 2*(s//2)+3
            if B % p**(2*((s+1)//2)) or d_val[-1] < floor:
                raise ArithmeticError(('lower bound', p, s))
            if s > 1 and s % 2 and (D//p**floor-delta*pow(lam,s//2,p)) % p:
                raise ArithmeticError(('odd digit', p, s))
        B0, L0 = B, L
    print(p, levels, h, delta, lam, d_val, quotient_val, flush=True)
    return ordinary, lam, delta


if __name__ == '__main__':
    total = ord_count = inert_count = 0
    exceptions, zeros = [], []
    print('p layers precision delta lambda v(D) v(quotient-diff) [values capped at precision]')
    for p in range(3, 252, 2):
        if any(p % a == 0 for a in range(3, isqrt(p)+1, 2)):
            continue
        deep = {3: 11, 5: 8, 7: 7, 11: 5, 13: 5, 17: 4, 19: 4}
        levels = deep.get(p, 3 if p <= 47 else 2)
        ordinary, lam, delta = check(p, levels)
        if not ordinary and lam != 1:
            exceptions.append((p, lam))
        if not ordinary and delta == 0:
            zeros.append(p)
        total += levels
        ord_count += int(ordinary)
        inert_count += int(not ordinary)
    print('all checks passed', total, ord_count, inert_count)
    print('inert lambda != 1', exceptions)
    print('inert delta == 0', zeros)
