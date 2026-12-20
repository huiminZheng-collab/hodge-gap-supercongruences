"""Direct finite-field tests of single-entry.md. Python 3.10 or later."""
from math import comb


def require(ok, *data):
    if not ok:
        raise ArithmeticError(data)


def low_columns(c, a):
    """Translate the full digit polynomial at all three residues."""
    d = c+2*a
    g = d//2-1
    # The common prefactor is (1-X^2)^(-d/2).
    cols = [[0]*g for _ in range(g)]
    pref = [0 if i%2 else comb(d//2+i//2-1,i//2)%3 for i in range(g)]
    # Every retained residue 2 contributes (X+1).
    # Every pair (0,1) contributes (X+1)(X+2)/2.
    for b in range(3):
        v = pref[:]
        for r in ([1]*c+[1,2]*a):
            v = [((b+r)*x+y)*r%3 for x,y in zip(v,[0]+v)]
        for j in range(g):
            cols[j] = [(x+y)%3 for x,y in zip(cols[j],v)]
            v = [(b*x+y)%3 for x,y in zip(v,[0]+v)]
    return cols


def dependent(cols):
    # Forward elimination in column order. Two disjoint bit sets store
    # the positions of digits 1 and 2, so negation exchanges the sets.
    basis = {}
    dep = []
    for j,col in enumerate(cols):
        u = sum(1<<i for i,t in enumerate(col) if t==1)
        v = sum(1<<i for i,t in enumerate(col) if t==2)
        while u|v:
            lead = (u|v)&-(u|v)
            if v&lead:
                u,v = v,u
            if lead not in basis:
                basis[lead] = u,v
                break
            # Add the negative of the normalized pivot.
            a,b = reversed(basis[lead])
            z,t = ~(u|v),~(a|b)
            u,v = (u&t)|(z&a)|(v&b),(v&t)|(z&b)|(u&a)
        else:
            dep.append(j)
    return dep


def apply(cols, v):
    return [sum(x*y for x,y in zip(row,v))%3 for row in zip(*cols)]


def val(n):
    r = 0
    require(n>0,'positive valuation argument')
    while n%3==0:
        r += 1
        n //= 3
    return r


def bound_terms(P,j):
    # For Z_0j, t is the distance to an earlier index in either sum.
    # Check the coefficients independently of the Laurent series.
    count = 0
    l = 0
    while 2*3**l <= 2*P+l:
        for t in range(l+1):
            for m in range(l-t+1):
                b = l-t-m
                for i,k in [(-t,j),(0,j-t)]:
                    y,x = P-i+m,P-k+b
                    if (x+y)%2:
                        continue
                    q = (x+y)//2
                    require(l>min(val(q),val(x),val(y)), 'term',P,j,t,m,b,i,k)
                    count += 1
        l += 1
    return count


def test(P,b):
    c = 2*P+2*b
    g = P+b-1
    cols = low_columns(c,0)
    expect = [P-2*b+3*i for i in range(b)]
    require(dependent(cols)==expect, 'pivots',P,b)
    f = [comb(P-2*b,i)%3 for i in range(P-2*b+1)]
    for i in range(b):
        require(len(f)-1==expect[i] and not any(apply(cols,f)), 'kernel',P,b,i)
        f = [(x-y)%3 for x,y in zip([0,0,0]+f,[0]+f+[0,0])]
    shifts = 0
    if P<=27 and b in (1,2):
        for a in (1,3,11,43):
            wide = low_columns(c,a)
            require(dependent(wide)==[i+a for i in expect], 'outer pivots',P,b,a)
            require(wide[a:]==[[0]*a+col for col in cols], 'shift',P,b,a)
            shifts += 1
    terms = 0
    if b==1 and P>=9:
        A = [int(i in (0,P-1)) for i in range(P)]
        B = [(i%2+int(i==1))%3 for i in range(P)]
        for f in (A,B):
            require(not any(sum(x*y for x,y in zip(f,v))%3
                            for v in cols[:P-2]), 'annihilator',P)
        j = 2*P//3-1
        require((A[0]*B[j]-A[j]*B[0])%3, 'forced entry',P,j)
        terms = bound_terms(P,j)
    return shifts, terms


def main():
    print('P choices-of-b kernel-vectors shifted-squares term-bounds')
    total = [0]*4
    for P,choices in ((3,[1]),(9,range(1,5)),(27,range(1,14)),
                      (81,[1,2,3,5,9,17,27,40]),(243,[1,3,19,81]),(729,[1])):
        cases = [test(P,b) for b in choices]
        row = [len(choices),sum(choices)]+[sum(x) for x in zip(*cases)]
        print(P,*row,flush=True)
        total = [x+y for x,y in zip(total,row)]
    print('total',*total)


if __name__ == '__main__':
    main()
