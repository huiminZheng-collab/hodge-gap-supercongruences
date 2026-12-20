"""Check the two finite identities directly, including the Euler factor."""
from math import comb, isqrt


def require(flag, msg):
    if not flag:
        raise ArithmeticError(msg)


def prime(p):
    return p >= 2 and all(p % i for i in range(2, isqrt(p)+1))


def invs(p, h):
    z = [0, 1]
    for k in range(2, h+1):
        z.append(-(p//k)*z[p % k] % p)
    return z


def check(p):
    h, n = (p-1)//2, (p-1)//4
    inv = invs(p, p-1)
    f = u = v = ll = kk = 0
    w = 1
    for d in range(h+1):
        f = (f+w) % p
        u = (u+w*kk) % p
        v = (v+w*ll*ll) % p
        if d < h:
            j = inv[2*d+1]
            kk, ll = (kk+j*ll) % p, (ll+j) % p
            w = -w*pow((h-d)*inv[d+1], 3, p) % p
    fact = [1]
    for k in range(1, 3*n+1):
        fact.append(fact[-1]*k % p)
    require(f and (f*fact[n]**3-(-1)**n*fact[3*n]) % p == 0, ('F', p))
    s = sum(t*t for t in inv[1:n+1]) % p
    require((u-2*v) % p == 0 and (12*u-f*s) % p == 0, ('moments', p))
    return s*inv[4] % p


if __name__ == '__main__':
    # Coefficients of sech from cosh(t)*sech(t)=1, as integers.
    e = [1]
    for k in range(1, 130):
        e.append(-sum(comb(2*k, 2*j)*e[j] for j in range(k)))
    count = small = 0
    zeros = []
    for p in range(5, 10001, 4):
        if prime(p):
            t = check(p)
            count += 1
            if p <= 257:
                require(e[(p-3)//2] % p == t, ('Euler recurrence', p))
                small += 1
            if not t:
                zeros.append(p)
    require(zeros == [149, 241], zeros)
    print('TWO_MOMENTS_OK split primes through 10000', count)
    print('INDEPENDENT_EULER_NUMBERS_OK through 257', small)
    print('EULER_ZEROS through 10000', zeros)
    # Separate known example. This does not test the entire intervening range.
    p = 2946901
    require(prime(p) and p % 4 == 1, 'large prime')
    s = sum(pow(j, -1, p)**2 for j in range(1, (p-1)//4+1)) % p
    require(not s, 'large Euler check')
    print('QUARTER_HARMONIC_ZERO', p)
