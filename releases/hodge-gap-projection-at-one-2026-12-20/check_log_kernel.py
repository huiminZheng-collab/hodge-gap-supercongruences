"""Independent checks of log-kernel.md. Standard Python 3.10 or newer."""
from fractions import Fraction as Q
from functools import lru_cache
from math import comb


def need(ok, *why):
    if not ok:
        raise ArithmeticError(why)


def mod(x, p):
    return x.numerator * pow(x.denominator, -1, p) % p


@lru_cache(None)
def choose(x, u):
    return choose(x, u-1) * (x-u+1) / u if u else Q(1)


@lru_cache(None)
def raw(p, y, x):
    """Direct ungrouped sum of skew (8), with doubled index arguments."""
    n = p-1
    if (x+y) % (2*n):
        return Q(0)
    total = Q(0)
    for u in range((x-1)//(2*n)+1):
        t = Q(x, 2) - n*u
        r = (x+y)//(2*n) - u
        total += (-1)**r * choose(-t-1, r-1) * choose(-t+u-1, u) / r
    return total


def series_test(p, size):
    # Compute z d/dz log G by triangular power series division.
    # G has the same coefficient at all terms of a given total degree.
    n = p-1
    terms = [(j*2*n, (-1)**j*choose(Q(1,2), j)) for j in range(1, size//(2*n)+1)]
    row = {0: [Q(0)]}
    count = 0
    for d,c in terms:
        v = [j*c for j in range(d+1)]
        for a,b in terms:
            if a > d:
                break
            prefix = [Q(0)]
            for t in row[d-a]:
                prefix.append(prefix[-1]+t)
            for j in range(d+1):
                v[j] -= b * (prefix[min(j,d-a)+1]-prefix[max(j-a,0)])
        row[d] = v
        for x in range(1,d):
            y = d-x
            h = raw(p,y,x)
            need(2*v[x] == x*h, 'log', p,x,y)
            need(h == raw(p,x,y), 'symmetry', p,x,y)
            if not x%2:
                q = d//(2*n)
                b = -Q((-1)**(x//2)*comb(d//2,x//2),q)
                need(mod(h-b,p)==0, 'integer coefficient',p,x,y)
            if not (x%p or y%p):
                need(mod(p*h-raw(p,y//p,x//p),p)==0, 'scaling',p,x,y)
            else:
                need(h.denominator%p, 'support',p,x,y)
            count += 1
    return count


def exponent(p,D):
    a = 0
    while (p if D%2 else p-1)*p**(a+1) <= D:
        a += 1
    return a


def rank(A,p):
    B = [r[:] for r in A if any(r)]
    if not B:
        return 0
    rank = 0
    for j in range(len(A)):
        i = next((i for i in range(rank,len(B)) if B[i][j]),None)
        if i is None:
            continue
        B[i], B[rank] = B[rank], B[i]
        y = pow(B[rank][j], -1, p)
        for k in range(rank+1,len(B)):
            if B[k][j]:
                t = B[k][j]*y
                B[k] = [(u-t*v)%p for u,v in zip(B[k],B[rank])]
        rank += 1
    return rank


def predicted(p,D,a,p1):
    """Cauchy blocks, their predicted ranks and the signed boundary."""
    n = p-1
    idx = list(range(2-D%2,D+1,2))
    pos = {v:j for j,v in enumerate(idx)}
    A = [[0]*len(idx) for _ in idx]
    b = 0
    for x0 in range(2-D%2,2*n,2):
        y0 = 2*n-x0
        t = x0*pow(2,-1,p)%p
        s = y0*pow(2,-1,p)%p
        xs = [(x0+2*n*u)*p**a for u in range(t+1) if (x0+2*n*u)*p**a<=D]
        ys = [(y0+2*n*v)*p**a for v in range(s+1) if (y0+2*n*v)*p**a<=D]
        b += min(len(xs),len(ys))
        for u,x in enumerate(xs):
            for v,y in enumerate(ys):
                A[pos[y]][pos[x]] = ((-1)**(v+1+u)*comb(t,u)*comb(s,v)
                                      *pow(u+v+1,-1,p))%p
    if D+2 == p**(a+2):
        star = pos[p**(a+1)*(p-2)]
        A[star][-1] = (A[star][-1]-p1)%p
        A[-1][star] = (A[-1][star]+p1)%p
    return idx,A,b


def case(p,d,coeff):
    D = d-2
    a = exponent(p,D)
    # A formal unit P(T)=(1+cT)/(1-cT) with P(-T)P(T)=1.
    # The theorem on the correction uses no further property of P.
    t = 0
    while (p-1)*p**(a+t) <= D+t:
        t += 1
    P = [1]+[2*coeff**u for u in range(1,t)]
    V = [1]
    for u in range(1,t):
        V.append(-sum(P[j]*V[u-j] for j in range(1,u+1)))
    idx,A,b = predicted(p,D,a,2*coeff)
    # An omitted summand has at least one extra digit even using only r<=q.
    terms = {}
    for m in range(t):
        for j in range(t-m):
            v = p**(a+m+j)*V[m]*P[j]
            if v:
                terms.setdefault((-2*(m+j))%(2*(p-1)),[]).append((m,j,v))
    B = []
    for i,y in enumerate(idx):
        row = []
        for k,x in enumerate(idx):
            selected = terms.get((x+y)%(2*(p-1)),[])
            z = sum((v*raw(p,y+2*m,x+2*j) for m,j,v in selected),Q(0))
            need(z.denominator%p, 'denominator',p,d,x,y,z)
            h = mod(z,p)
            need(h==A[i][k], 'top entry',p,d,x,y,h,A[i][k])
            row.append(h)
        B.append(row)
    need(rank(B,p)==b and (a==0 or b>0), 'rank',p,d)
    return len(idx)**2,a,b


def main():
    totals = [0,0,0,0,0]
    print('p cases series-coefficients matrix-entries positive-loss boundary max-loss')
    for p,last in [(3,111),(5,151),(7,111),(11,135),(13,175)]:
        count = series_test(p,140)
        ds = set(range(3,last+1))
        if p == 3:
            ds.update((163,164,242,243,244,245))
        if p == 5:
            ds.update((200,201,202,250,251,252))
        if p == 7:
            ds.update((294,295,296,343,345))
        rows = [(d,case(p,d,c)) for d in sorted(ds)
                for c in ((0,1) if d in (p*p,p**3,p**4,p**5) else (1,))]
        x = [len(rows),count,sum(t for d,(t,a,b) in rows),
             sum(a>0 for d,(t,a,b) in rows),
             sum(d==p**(a+2) for d,(t,a,b) in rows)]
        print(p,*x,max(a for d,(t,a,b) in rows),flush=True)
        totals = [i+j for i,j in zip(totals,x)]
    print('total',*totals)


if __name__ == '__main__':
    main()
