"""Check the all-layer application using direct truncated sums only."""
from math import comb, prod


def require(ok, info):
    if not ok:
        raise ArithmeticError(info)


def summation(n, t, p, modulus):
    # Recur on the individual upper parameters using unit parts.
    a = [1, 1, 1]
    v = [0, 0, 0]
    out = 1
    for k in range(1, (n+1)//2):
        q, e = 2*k, 0
        while q % p == 0:
            q //= p
            e += 1
        u = pow(q, -1, modulus)
        for i in range(3):
            b = 2*k-1-t[i]*n
            if not b:
                return out
            v[i] -= e
            while b % p == 0:
                v[i] += 1
                b //= p
            require(v[i] >= 0, ('integrality', p, n, k))
            a[i] = a[i]*b*u % modulus
        out = (out+prod(a)*pow(p, sum(v), modulus)) % modulus
    return out


def form(t):
    return 3*sum(x*x for x in t)+sum(t)**2


def euler(k, p):
    a = [1]
    for j in range(1, k//2+1):
        a.append(-sum(b*comb(2*j, 2*i) for i, b in enumerate(a)) % p)
    return a[-1]


def run(p, depth):
    modulus = p**(3*depth+6)
    n = (p-1)//4
    f = (-1)**n*comb(3*n, n)*comb(2*n, n) % p
    c = f*euler(p-3, p)*pow(12, -1, p) % p
    triples = [(0, 0, 0), (1, 0, 0), (1, 1, 1), (-1, 2, 3), (1, -2, -2),
               (3, 0, 0), (-3, -1, -4)]
    prev = [1]*len(triples)
    digits = []
    previous_corrections = [0]*len(triples)
    for r in range(1, depth+1):
        now = [summation(p**r, t, p, modulus) for t in triples]
        require(all(a % p for a in now), ('unit', p, r))
        ratios = [x*pow(y, -1, modulus) % modulus for x, y in zip(now, prev)]
        m = p**(2*r)
        for index, (t, a) in enumerate(zip(triples, ratios)):
            scaled = (a-ratios[0])//m
            require((scaled-previous_corrections[index]) % p**(r-1) == 0,
                    ('lift', p, r, t))
            previous_corrections[index] = scaled
            require((a-ratios[0]-m*c*form(t)) % (m*p) == 0, ('layer', p, r, t))
        require((ratios[4]-ratios[5]) % (m*p) == 0, ('isometry', p, r))
        digits.append(((ratios[1]-ratios[0])//m) % (p*p))
        prev = now
    if p in (149, 241):
        known = {149: [125, 126], 241: [111, 92]}
        require(digits == [p*i for i in known[p]], ('exact exceptional pair', p))
    print('p', p, 'Sun minus cubic divided by p^(2r) mod p^2', digits)
    return depth*len(triples)


if __name__ == '__main__':
    total = 0
    for p, depth in [(5, 6), (13, 4), (17, 3), (29, 3), (37, 2), (41, 2),
                     (53, 2), (61, 2), (73, 2), (97, 2), (149, 2), (241, 2)]:
        total += run(p, depth)
    print('DIRECT_LAYER_CASES_OK', total)
