"""Local checks for greene-extension.md. Requires only Python 3.8+.

The p=5 certificate uses the integer multinomial recurrence. The other
checks are diagnostics independent of the formal Fredholm calculation.
"""


def require(ok, *context):
    if not ok:
        raise ArithmeticError(context)


def unit(n, p):
    e = 0
    while n % p == 0:
        e += 1
        n //= p
    return n, e


def vp(n, p, precision):
    n %= p**precision
    return unit(n, p)[1] if n else precision


def multinomials(n):
    c = 1
    for k in range(1, n+1):
        yield c
        c, r = divmod(c*(4*k-3)*(4*k-2)*(4*k-1)*(4*k), k**4)
        require(not r, 'multinomial', k)


def certificate():
    p = 5
    m = p**17
    targets = [p**j for j in range(6)]
    b = []
    coeff, step, acc = 1, pow(256, -1, m), 0
    for n, c in enumerate(multinomials(p**5), 1):
        acc = (acc+(c % m)*coeff) % m
        if n in targets:
            b.append(acc)
        coeff = coeff*step % m
    a = [p]
    for j in range(1, 6):
        prev = 0 if j == 1 else b[j-2]
        digit, rem = divmod((b[j]-p*p*prev) % m, p**(3*j-1))
        require(not rem, 'p=5 normalization', j)
        a.append(digit % p**3)
    d = a[:]
    for i in range(3):
        d = [(x-(p**i*d[k-1] if k else 0)) % p**3 for k, x in enumerate(d)]
    print('p=5 exact B mod 5^17', b)
    print('p=5 normalized errors mod 125', a)
    print('p=5 scaled numerator mod 125', d)
    require(d[3] % 5 == d[4] % 25 == d[5] % 125 == 0, 'p=5 certificate')


def field_table(p, deg):
    # F_p or F_p[T]/(T^2-d), coded by x+p*y for x+y*T.
    q = p**deg
    d = next(i for i in range(2, p) if pow(i, (p-1)//2, p) == p-1)

    def times(x, y):
        a, b = x % p, x//p
        c, e = y % p, y//p
        return ((a*c+d*b*e) % p) + p*((a*e+b*c) % p)

    for g in range(2, q):
        seq, position = [], {}
        x = 1
        while x not in position:
            position[x] = len(seq)
            seq.append(x)
            x = times(x, g)
        if len(seq) == q-1:
            break
    require(len(seq) == q-1, 'finite field', q)
    # log_g(1-g^i). The only undefined entry occurs at i=0.
    return [position.get((1-x) % p+p*((-(x//p)) % p))
            for x in seq]


def split_check(p, deg):
    log = field_table(p, deg)
    n = len(log)
    require(n % 4 == 0 and log[0] is None, 'split', p, deg)
    # Counts in Z[i] in the basis (1,i).
    val = [0, 0]
    for i in range(1, n):
        for j in range(1, n):
            k = (-i-j) % n
            if k:
                a = (log[i]-log[j]+2*log[k]) % 4
                val[a % 2] += 1 if a < 2 else -1
    require(val == [2*p**deg if deg == 2 else 0, 0], 'split count', p, deg, val)
    if deg == 2:
        # Jacobi sums in the basis 1, zeta8, zeta8^2, zeta8^3.
        jac = []
        for u in (1, 5):
            j = [0]*4
            for i in range(1, n):
                a = (u*i+4*log[i]) % 8
                j[a % 4] += 1 if a < 4 else -1
            require(j[1:] == [0]*3 and abs(j[0]) == p, 'Jacobi', p, u, j)
            jac.append(j[0])
        require(sum(x*x for x in jac) == val[0], 'Watson', p)
        print('q', n+1, 'H', val, 'Jacobi', jac)
    else:
        print('q', n+1, 'H', val)


def nonsplit_check(p):
    log = field_table(p, 2)
    n = len(log)
    val = [0, 0]
    for i in range(1, n):
        k = (-(p+1)*i) % n
        if k:
            e, rem = divmod(log[k], p+1)
            require(not rem, 'norm character', p, k)
            a = (log[i]+2*e) % 4
            val[a % 2] -= 1 if a < 2 else -1
    require(val == [0, 0], 'nonsplit count', p, val)
    print('q', p, 'H', val)


def matrix_check(p, precision=16):
    # Interpolate the moments U(x^j)(a) at a=0,...,d-1.
    # Rows i>=d are zero mod p^d. Newton inversion loses <=v_p((d-1)!).
    d = precision
    loss = 0
    while True:
        loss = sum(unit(i, p)[1] for i in range(1, d))
        if d >= precision+loss:
            break
        d += 1
    mod, full = p**precision, p**d
    coeff = [unit(x, p) for x in multinomials(p*d)]
    samples = []
    for a in range(d):
        x, e = coeff[a]
        row = [0]*d
        for b in range(p):
            k = p*a+b
            y, f = coeff[k]
            require(f >= e, 'weight', p, a, b)
            w = pow(x, -1, full)*y*p**(f-e)*pow(256, a-k, full) % full
            for j in range(d):
                row[j] = (row[j]+w) % full
                w = w*k % full
        samples.append(row)
    matrix = [[0]*d for _ in range(d)]
    falling, fact = [1], 1
    for k in range(d):
        u, e = unit(fact, p)
        inv = pow(u, -1, mod)
        for j, sample in enumerate(samples[0]):
            z, rem = divmod(sample, p**e)
            require(not rem, 'finite differences', p, j, k)
            z = z*inv % mod
            for i, c in enumerate(falling):
                matrix[i][j] = (matrix[i][j]+z*c) % mod
        samples = [[(y-x) % full for x, y in zip(a,b)]
                   for a,b in zip(samples,samples[1:])]
        falling = [x-k*y for x,y in zip([0]+falling,falling+[0])]
        fact *= k+1
    power, traces = matrix, []
    for r in range(1, 7):
        tr = sum(power[i][i] for i in range(d)) % mod
        q = p**r
        predicted = (q*(1+(-1)**r)+q**3*pow(1-q, -1, mod)) % mod
        require(tr == predicted, 'trace', p, r, tr, predicted)
        traces.append(tr)
        cols = list(zip(*matrix))
        power = [[sum(x*y for x,y in zip(row,col)) % mod for col in cols]
                 for row in power]
    print('p', p, 'interpolation size', d, 'traces 1..6 mod p^'+str(precision), traces)


def layers(p, depth):
    # Independent product of the three Pochhammer ratios, prime parts tracked.
    precision = 4*depth+2
    m = p**precision
    b = [1]
    u, e, acc = 1, 0, 1
    for k in range(1, p**depth):
        a, ea = unit(4*k-3, p)
        c, ec = unit(4*k-1, p)
        d, ed = unit(2*k-1, p)
        h, eh = unit(k, p)
        e += ea+ec+ed-3*eh
        require(e >= 0, 'coefficient', p, k)
        u = u*a*c*d*pow(32*h**3, -1, m) % m
        acc = (acc+u*p**e) % m
        if k+1 == p**len(b):
            b.append(acc)
    orders, digits, four, prev = [], [], [], 0
    for s in range(1, depth+1):
        delta = b[s]-(0 if s == 1 else p*p*b[s-2])
        order = vp(delta, p, precision)
        require(order >= 3*s-1, 'order', p, s)
        orders.append(order)
        digits.append((delta//p**(3*s-1)) % p)
        if s >= 2:
            v4 = vp(delta-p**3*prev, p, precision)
            require(v4 >= 4*s-3, 'four-term', p, s)
            four.append(v4)
        prev = delta
    print('p', p, 'orders', orders, 'digits', digits, 'four-term orders', four)


if __name__ == '__main__':
    certificate()
    for p in [5, 7, 13, 23, 29, 31]:
        if p % 8 == 5:
            split_check(p, 1)
        else:
            nonsplit_check(p)
        split_check(p, 2)
        matrix_check(p)
    for p, depth in [(5,7), (7,6), (13,4), (23,3), (29,3), (31,3), (37,3), (47,3)]:
        layers(p, depth)
    print('all checks passed')
