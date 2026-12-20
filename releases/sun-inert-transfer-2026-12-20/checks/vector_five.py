"""Finite residue and minor checks for vector-five.md. Python 3.9+, stdlib only."""
from itertools import combinations


def require(condition, *context):
    if not condition:
        raise ArithmeticError(*context)


def table(p):
    """Work modulo (p**2, X**6). Each list starts at the constant term."""
    q = p*p
    one = (1, 0, 0, 0, 0, 0)

    def multiply(a, b):
        return tuple(sum(a[j]*b[i-j] for j in range(i+1)) % q for i in range(6))

    def linear(a, constant, coefficient=1):
        return tuple((x*constant + y*coefficient) % q for x, y in zip(a, (0,)+a))

    def interval(n):
        y = one
        for j in range(1, n+1):
            if j % p:
                y = linear(y, 1, pow(j, -1, q))
        return y

    upper = tuple(i*pow(4, -1, q) % q for i in (1, 2, 3))
    f = one
    for u in upper:
        f = multiply(f, interval(u-1))
    block = interval(q-1)
    require(all(x % p == 0 for x in block[1:]), p, 'block')
    # The number of full p^2-blocks is congruent to -3/2 mod p for l >= 3.
    for _ in range((-3*pow(2, -1, p)) % p):
        f = multiply(f, block)
    print('p', p, 'f mod (p^2, X^6)', f)
    h = [[0]*10 for _ in range(6)]
    for t in range(p):
        if t:
            inverse = tuple((-1)**r*pow(t, -r-1, q) % q for r in range(6))
            for u in upper:
                f = multiply(linear(f, u+t-1), inverse)
        if p == 5:
            print('phi', t, f[:4])
        term = f
        for j in range(10):
            for i, value in enumerate(term):
                h[i][j] = (h[i][j]+value) % q
            term = linear(term, t)
    for i in range(1, 6):
        print('row', i, h[i])
    return h


def check_minors(p):
    h = table(p)
    if p == 5:
        require(all((h[5][j]+2*h[1][j]) % 5 == 0 for j in range(8)),
                'proportional rows')
    count = 0
    for n in range(1, 10):
        want = max(3*n-1, 4*n-3, 5*n-(7 if p == 5 else 6), 6*n-11, 7*n-18)
        require(10+n*(n-1)//2 >= want, p, n, 'large index')
        minimum = 100
        for rows in combinations(range(1, 10), n):
            for index in (0,)+rows:
                cols = tuple(0 if index == j else j for j in rows)
                gains = {}
                for i in rows:
                    if i > 5:
                        gains[i] = 0
                    else:
                        gains[i] = min(int(h[i][j] % p == 0)+int(h[i][j] == 0)
                                       for j in cols)
                bound = sum(rows)+sum(gains.values())
                if (p == 5 and rows[-1] <= 7 and gains.get(1) == 0
                        and gains.get(5) == 0):
                    bound += 1
                require(bound >= want, p, rows, cols, bound, want)
                minimum = min(minimum, bound)
                count += 1
        print('size', n, 'lower bound for rows in 1..9', minimum, 'target', want)
    print('minors checked', count)


def direct(p, depth):
    """Direct coefficient ratios with the p-valuation tracked separately."""
    precision = 7*(depth+1)+2
    modulus = p**precision
    multipliers = (1, 2, 3, p)
    sums = {m: [0]*(depth+1+int(p == 5 and m == 1)) for m in multipliers}
    positions = {}
    for m in multipliers:
        for j in range(len(sums[m])):
            positions.setdefault(m*p**j, []).append((m, j))
    exponent, unit, total = 0, 1, 0
    for k in range(max(positions)):
        total = (total+unit*pow(p, exponent, modulus)) % modulus
        for m, j in positions.get(k+1, ()):
            sums[m][j] = total
        num = (4*k+1)*(4*k+2)*(4*k+3)
        den = (4*k+4)**3
        while num % p == 0:
            num //= p
            exponent += 1
        while den % p == 0:
            den //= p
            exponent -= 1
        require(exponent >= 0, 'valuation', p, k)
        unit = unit*num*pow(den, -1, modulus) % modulus
    for m, b in sums.items():
        a = [(x-(p*p*b[j-2] if j >= 2 else 0)) % modulus for j, x in enumerate(b)]
        for r, loss in ((3, 1), (4, 3), (5, 7 if p == 5 else 6), (6, 11), (7, 18)):
            if r > 3:
                a = [(x-(p**(r-1)*a[j-1] if j else 0)) % modulus
                     for j, x in enumerate(a)]
            for s in range(1, len(b)):
                require(a[s] % (p**max(0, r*s-loss)) == 0, p, m, r, s)
            if p == 5 and m == 1 and r in (4, 5, 6):
                start = max(4, r-1)
                digits = [a[s]//p**(r*s-loss) % p for s in range(start, len(b))]
                require(all(digit == 1 for digit in digits), 'sharpness', p, r, digits)
                print('p=5 m=1 r', r, 'first digits from s', start, digits)
    print('direct', p, 'depths by multiplier', {m: len(b)-1 for m, b in sums.items()})


if __name__ == '__main__':
    for prime in (5, 7):
        check_minors(prime)
    for prime, max_depth in ((5, 6), (7, 5), (13, 4), (23, 3)):
        direct(prime, max_depth)
