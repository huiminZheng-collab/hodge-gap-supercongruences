"""Check the valuation arguments in short-middle.md using factorial valuations."""



def check(ok, *data):
    if not ok:
        raise ArithmeticError(data)


def v(n):
    check(n > 0, n)
    i = 0
    while n % 3 == 0:
        i += 1
        n //= 3
    return i


def test(k):
    h = 3**k
    p = 9*h
    factorial = [0]
    for m in range(1, 16*h + 1):
        factorial.append(factorial[-1]+v(m))

    def pole(y, x):
        if (x+y) % 2:
            return -100
        return v(x+y)+factorial[x]+factorial[y]-factorial[x+y]

    tests = [h, 2*h, 4*h, 5*h]
    for m in range(k):
        tests += [3**m, h+3**m, 3*h+3**m]
    for x in tests:
        for l in range(1, k+2):
            check(v(x+l) < l, x, l)

    def probe(z):
        a = v(z)
        if a == k+1:
            check(z == 6*h, z)
            return 2*h
        if a == k:
            check(z == 7*h, z)
            return h
        if z % 2:
            return 3**a
        return (3 if z < 6*h else 1)*h+3**a

    def shifts(y):
        return [(a, v(y+a)) for a in range(1, k+2) if v(y+a) >= a]

    for q in range(1, k):
        for anchor in (3*h + 3**q, 3*h + 2*3**q):
            check(not shifts(anchor), anchor)
            for x in tests:
                if v(x) >= q and x % 2 == anchor % 2:
                    check(pole(anchor, x) == q, anchor, x, q)

    bad = multi = deep = pairs = 0
    ys = [y for y in range(5*h+1, 7*h) if y % h]
    xs = ys+[4*h, 5*h]
    # All possible representative pairs through k=5, then boundary samples.
    if k > 5:
        xs = [4*h, 5*h]
        for m in range(k):
            for c in (5*h, 6*h):
                xs += [c+3**m, c+h-3**m]
    for y in ys:
        q = v(y)
        x = probe(y)
        check(x in tests and v(x) == q and pole(y, x) == q, y, x)
        exceptions = shifts(y)
        bad += len(exceptions)
        multi += int(len(exceptions) > 1)
        for a, m in exceptions:
            check(3**q <= a <= m <= k+1, y, a, m)
            check(all(b > m for b, n in exceptions if a != b and n >= m))
            x = probe(y+a)
            check(x in tests, x)
            check(v(x) == min(m, k) and pole(y+a, x) == min(m, k), y, a, m, x)
            deep += int(m > k)
        for x in xs:
            if v(x) < q:
                continue
            check(y+x > p and pole(y, x) < q, y, x)
            for a, m in exceptions:
                check(pole(y+a, x) < min(m, k), y, a, x)
                if m > k:
                    check(pole(y+a, x+1) < k+1, y, a, x)
            pairs += 1
    print(f"k={k} rows={len(ys)} exceptional={bad} multiple={multi} "
          f"deep={deep} representative checks={pairs}")


if __name__ == "__main__":
    for size in range(2, 9):
        test(size)
