"""Check the diagonal flag constraints by direct elimination over F_3."""
from check_single_entry import low_columns, require, dependent


def bits(v):
    return tuple(sum(1<<i for i,x in enumerate(v) if x==a) for a in (1,2))


def scale(t, u):
    return u if t==1 else u[::-1] if t==2 else (0,0)


def add(x,y):
    a,b = x
    c,d = y
    e,f = ~(a|b),~(c|d)
    return (a&f)|(c&e)|(b&d), (b&f)|(d&e)|(a&c)


def product(x,y):
    a,b = x
    c,d = y
    return (a&c)|(b&d), (a&d)|(b&c)


def insert(basis,u):
    a,b = u
    while a|b:
        i = (a|b)&-(a|b)
        if b&i:
            a,b = b,a
        if i not in basis:
            basis[i] = b,a
            return
        a,b = add((a,b),basis[i])


def test(P,b):
    n = P-2*b
    eta = 1
    while eta<b:
        eta *= 3
    require(n>=6*eta, P,b)
    cols = [v[:n] for v in low_columns(2*P+2*b,0)[:n]]
    middle = [v[2*b:4*b] for v in cols[:2*b]]
    require(not dependent(middle), 'middle rank', P,b)
    rows = [(1<<i,0) for i in range(n)]
    equations = {}
    even_mask = sum(1<<i for i in range(0,n,2))
    for j,v in enumerate(cols):
        col = bits(v)
        pivot = None
        values = []
        for row in rows:
            a,bits2 = product(row,col)
            t = (a.bit_count()-bits2.bit_count())%3
            values.append(t)
            if t and pivot is None:
                pivot = scale(t,row)
            # Sum_i row_i v_i (tau_i - tau_j) = 0.
            eq = add((a,bits2),scale((-t)%3,(1<<j,0)))
            x,y = eq
            require(((x&even_mask).bit_count()-(y&even_mask).bit_count())%3==0,
                    'parity', P,b,j)
            insert(equations,eq)
        if pivot is not None:
            rest = [add(row,scale((-t)%3,pivot)) for row,t in zip(rows,values)]
            rows = [r for r in rest if r!=(0,0)]
    require(len(equations)==n-2,'diagonal rank', P,b,n,len(equations))
    print(P,b,eta,n,len(equations),len(rows),flush=True)


if __name__ == '__main__':
    print('P b eta n diagonal-rank final-left-nullity')
    for P,b in [(27,3),(81,2),(81,3),(81,9),(243,4),(243,5),(243,8),(243,9),(729,27)]:
        test(P,b)
