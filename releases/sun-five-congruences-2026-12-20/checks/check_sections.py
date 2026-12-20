"""Direct finite checks for periods.tex and coefficients.tex. Python 3.8+."""
from math import comb, isqrt


def eval_at(coeff, x, m):
    y = 0
    for a in reversed(coeff):
        y = (x*y+a) % m
    return y


def equals(a, b, mod, *location):
    if (a-b) % mod:
        raise ArithmeticError((location, a, b, mod))


def periods(p, G, cb):
    m = p*p
    h, r = (p-1)//2, p//4
    sign = (-1)**r
    fermat = (pow(2, p-1, m)-1)//p
    L = [cb[k]**2*pow(16, -k, m) % m for k in range(h+1)]
    Q = [comb(h, k)**2 % p for k in range(h+1)]
    E = [sum(Q[j]*pow(j-i, -1, p) for j in range(i+1, h+1)) % p for i in range(h)]
    D = [0]+E
    F = [G[k]*pow(16, -k, m) % m for k in range(p)]
    for z in range(2, p):
        for zz in [z, z+p]:
            u = zz*pow(zz-1, -1, m) % m
            B = (1-pow(zz, p, m))*pow(1-zz, -1, m) % m
            equals(eval_at(F, zz, m), B*eval_at(L, u, m)-p*eval_at(D, u, p),
                   m, 'transfer', p, zz)
    coeff = sum((-1)**i*comb(h, i)*(1 if h == 2*i else p*pow(h-2*i, -1, m))
                for i in range(r+1))
    equals(eval_at(L, -1, m), coeff, m, 'period coefficient', p)
    wr = [0]*(2*h+1)
    for i, c in enumerate(Q):
        for j, d in enumerate(Q):
            wr[i+j] -= c*d
        for j, d in enumerate(E):
            wr[i+j] += c*d*(j-i)
            wr[i+j+1] -= c*d*(j-i)
    wr[0] += 1
    if any(x % p for x in wr):
        raise ArithmeticError(('Wronskian', p))
    if p % 4 == 1:
        x = next(x for x in range(-isqrt(p), isqrt(p)+1)
                 if x % 4 == 1 and p-x*x == 4*isqrt((p-x*x)//4)**2)
        U = 2*x-p*pow(2*x, -1, m)
        equals(comb(h, r), (1+p*fermat*pow(2, -1, m))*U, m, 'CDE', p)
        targets = [U, sign*U, sign*U]
    else:
        unit = p*pow(2*comb(2*r, r), -1, m)
        targets = [2*unit, -3*sign*unit, sign*unit]
    for den, answer in zip([-16, 8, 32], targets):
        equals(eval_at(G[:p], pow(den, -1, m), m), answer, m, 'period', den, p)


def sparse_power(n, m, mod):
    # Reeve tetrahedron of determinant 3, and a translated square.
    V = [(0,0,0,1), (1,0,0,-1), (0,1,0,-1), (1,1,3,1)]
    W = [(0,0,-1,-1), (0,1,-1,1), (1,0,-1,-1), (1,1,-1,-1)]
    a = {(0,0,0): 1}
    for row in [V]*n+[W]*m:
        b = {}
        for (x,y,z), c in a.items():
            for i,j,k,t in row:
                key = x+i,y+j,z+k
                b[key] = (b.get(key,0)+c*t) % mod
        a = b
    return a


def check_support(p, r):
    scale = p**r
    mod = scale**2
    current = []
    for factor in (scale, scale//p):
        poly = sparse_power(factor, 2*factor, mod)
        current.append({(i//factor,j//factor,k//factor): v for (i,j,k),v in poly.items()
                        if v and i % factor == j % factor == k % factor == 0})
    if current[0] != current[1]:
        raise ArithmeticError(('Laurent', p, r))


if __name__ == '__main__':
    cap = 729
    cb = [comb(2*k, k) for k in range(cap+1)]
    G = [sum((4**k*cb[k])*cb[n-k]**2 for k in range(n+1)) for n in range(cap+1)]
    primes = [p for p in range(3, 252, 2)
              if all(p % k for k in range(3, isqrt(p)+1, 2))]
    count = 0
    for p in primes:
        periods(p, G, cb)
        scale = p
        while scale <= cap:
            for i in range(scale, cap+1, scale):
                equals(G[i], G[i//p], scale**2, 'dilation', i, p, scale)
                count += 1
            scale *= p
    print('2.3 odd primes', len(primes), 'sums', 3*len(primes),
          'general transfers', sum(2*(p-2) for p in primes))
    print('2.5 direct convolution comparisons', count, 'maximum index', cap)
    settings = [(3,1), (3,2), (5,1), (7,1), (11,1)]
    for p, r in settings:
        check_support(p, r)
    print('mixed Laurent powers', settings)
    print('all checks passed')
