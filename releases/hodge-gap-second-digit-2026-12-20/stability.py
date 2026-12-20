"""Low determinants on repeated residue lists. Standard library only."""

from itertools import combinations_with_replacement


def demand(test, *why):
    if not test:
        raise ArithmeticError(why)


def matrix(p, data, size):
    # Expand D(X+b) using multiplicities of its linear factors.
    mult = [sum((x-1) % p >= j for x in data) for j in range(1,p)]
    cols = [[0]*size for _ in range(size)]
    for b in range(p):
        r = [1] + [0]*(size-1)
        for j,k in enumerate(mult,1):
            step = 1
            inv = pow(j,-1,p)
            while k:
                for _ in range(k % p):
                    if step >= size:
                        r = [((j+b)*inv*x) % p for x in r]
                    else:
                        r = [((j+b)*x+y)*inv % p for x,y in zip(r,[0]*step+r)]
                step *= p
                k //= p
        for i in range(size):
            cols[i] = [(x+y)%p for x,y in zip(r,cols[i])]
            r = [(b*x+y)%p for x,y in zip(r,[0]+r)]
    return cols


def determinant(p, cols):
    a = [r[:] for r in cols]
    n = len(a)
    v = 1
    for i in range(n):
        j = next((j for j in range(i,n) if a[j][i]), None)
        if j is None:
            return 0
        if i != j:
            v = -v
            a[i],a[j] = a[j],a[i]
        v = v*a[i][i] % p
        inv = pow(a[i][i],-1,p)
        for j in range(i+1,n):
            if a[j][i]:
                c = inv*a[j][i] % p
                a[j] = [(x-c*y)%p for x,y in zip(a[j],a[i])]
    return v


def det(p, data, size=None):
    if size is None:
        size = (len(data)-1)//2
    return determinant(p,matrix(p,data,size))


def modify(P, base, sign, extra):
    data = list(base)*P
    if sign > 0:
        data.extend(extra)
    else:
        for x in extra:
            data.remove(x)
    return data


def lists(p, b):
    for js in combinations_with_replacement(range((p+1)//2), b):
        yield [x for j in js for x in ((-j) % p, (1+j) % p)]


def one_half(p, t):
    P, theta = p**t, (p+1)//2
    total = [0,0,0,0]
    for b in range(1,5):
        for base in lists(p,b):
            d0 = det(p,base,b)
            for sign in (1,-1):
                if sign < 0 and theta not in base:
                    continue
                alpha = modify(P,base,sign,[theta])
                small = modify(1,base,sign,[theta])
                left = det(p,alpha)
                right = pow(d0,P-1,p)*det(p,small) % p
                demand(left == right, 'one half',p,t,b,base,sign,left,right)
                total[sign < 0] += 1
                total[2] += not d0
                total[3] += bool(left)
    print(p, t, *total)


def check_family(p, base, sign, extra, expected):
    b, c = len(base)//2, len(extra)
    l = c*(p-1)//2 + ((c-1)//2 if sign > 0 else c//2+1)
    P = p
    while P <= l:
        P *= p
    values = [det(p,modify(Q,base,sign,extra)) for Q in (P,p*P)]
    demand(values == [expected,expected], p,base,sign,extra,values)
    print(p,b,c*sign,P,*values)


if __name__ == '__main__':
    print('p t plus minus singular-base nonzero')
    for p,t in ((3,1),(3,2),(3,3),(5,1),(5,2),(7,1),(11,1)):
        one_half(p,t)
    print('p b signed-c P det(P) det(pP)')
    for p,sign,c,expected in ((3,-1,2,2),(3,1,3,0),(5,1,2,3),
                               (5,-1,2,2),(5,1,3,1),(5,-1,3,4),
                               (7,1,2,0),(7,1,3,4)):
        theta = (p+1)//2
        check_family(p,[theta]*2,sign,[theta]*c,expected)
    check_family(5,[2,4],1,[3,3],2)
