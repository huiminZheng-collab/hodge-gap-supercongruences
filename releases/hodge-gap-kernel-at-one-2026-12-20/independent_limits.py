"""Independent local orbit count, using residue multiplicities and X^p=X+Y.
Python 3.10+, no imports from the other computations.
"""
from collections import Counter
from functools import lru_cache
from math import comb, gcd


def patterns(p):
    # One four-bit digit stores c_j, the number of pairs with threshold <j.
    # For d <= 31 each c_j <= 15. Half residues contribute zero.
    # Initialize by arbitrary copies of denominator two.
    h = p//2
    data = [Counter() for _ in range(32)]
    for counts in data:
        counts[0] = 1
    for m in range(p-1, 2, -1):
        small = [(-i*pow(m,-1,p)) % p for i in range(1,m) if gcd(i,m)==1]
        code = sum(sum(r<j for r in small) << (4*(j-1)) for j in range(1,h+1))
        for n in range(len(small),32):
            for mask,weight in data[n-len(small)].items():
                data[n][mask+code] += weight
    return data


def rank(vectors, p):
    pivots = {}
    for x in vectors:
        while any(x):
            j = max(i for i,t in enumerate(x) if t)
            if j not in pivots:
                s = pow(x[j], -1, p)
                pivots[j] = [s*v % p for v in x]
                break
            x = [(a-x[j]*b) % p for a,b in zip(x,pivots[j])]
    return len(pivots)


def projection(U, d, p):
    # Called only after an actual failure of the column rank test.
    g, D, n = (d-1)//2, d-2, p-1
    if D >= n*p:
        raise ArithmeticError(d,p)
    sign = -1 if d%2==0 else 1
    pairs = [(i,j) for i in range(g) for j in range(g)
             if (i<j or (sign==1 and i==j)) and (D-i-j)%n in (0,n-1)]
    equations = [[((u[i]*v[j] + sign*u[j]*v[i]) % p) for i,j in pairs]
                 for b,u in U.items() for a,v in U.items() if a+b <= D]
    return rank(equations,p)==len(pairs)


def count(d,p,inventory):
    h, g, D = p//2, (d-1)//2, d-2
    # D_0(Z) is the product of (1+Z/j)^(d-c_j) (1-Z/j)^c_j.
    def digits(lo,hi,code):
        return [(j, (code >> (4*(j-lo))) & 15) for j in range(lo,hi)]

    @lru_cache(None)
    def part(lo,hi,code):
        if hi-lo==1:
            rows = []
            for b in range(h+1):
                # Binomial expansion at b, including the singular case b=j.
                j, c = lo, code
                def term(t,n):
                    a = pow(t,-1,p)
                    return [comb(n,l)*a**l*pow(1+b*a,max(n-l,0),p) % p
                            for l in range(3)]
                u,v,w = term(j,d-c)
                a,b0,c0 = term(-j,c)
                rows.append((a*u%p,(a*v+b0*u)%p,(a*w+b0*v+c0*u)%p))
            return rows
        m = (lo+hi)//2
        right,left = divmod(code,1 << (4*(m-lo)))
        return [(u*a%p,(v*a+u*b)%p,(w*a+v*b+u*c)%p)
                for (u,v,w),(a,b,c) in zip(part(lo,m,left),part(m,hi,right))]

    # Multiply polynomial factors via integer substitution in base 2^24.
    # Each convolution coefficient is <= 435*28^2. Reduce after each product.
    base = 1<<24
    @lru_cache(4096)
    def packed(lo,hi,code):
        if lo+1==hi:
            v = pow(lo,-1,p)
            poly = 1
            for t in [v]*(d-code)+[p-v]*code:
                poly = reduce_poly(poly*(1+t*base))
            return poly
        m = (lo+hi)//2
        right,left = divmod(code,1 << (4*(m-lo)))
        return reduce_poly(packed(lo,m,left)*packed(m,hi,right))

    def reduce_poly(x):
        return sum(((x >> (24*i))%base%p) << (24*i) for i in range((x.bit_length()+23)//24))

    def raw(mask):
        # Trace on F_p[Y][X]/(X^p-X-Y) is minus the coefficient of X^(p-1).
        # Pack Y coefficients in 64-bit slots. Each exponent is <= d*h+D.
        # Its reduction tree has depth <= (d*h+D)/(p-1) <= 21,
        # so each slot stays <= (d*h+1)*(p-1)*2^21 < 2^64.
        f = packed(1,h+1,mask)
        rows = [(f >> (24*i)) % base for i in range(d*h+1)]
        k = 64
        for i in range(len(rows)-1,p-1,-1):
            rows[i-p+1] += rows[i]
            rows[i-p] += rows[i] << k
        def coeffs():
            for _ in range(D+1):
                x = rows[p-1]
                yield [-(x >> (k*i) & ((1<<k)-1)) % p for i in range(g)]
                rows[:p] = [x<<k,rows[0]+x]+rows[1:p-1]
        return list(coeffs())

    def normalize(v):
        # Substitute Y=X^p-X and restore the prefactor through degree g-1.
        b = [0]*g
        for i,x in enumerate(v):
            for j in range(i+1):
                if i+j*(p-1) < g:
                    b[i+j*(p-1)] += (-1)**(i-j)*comb(i,j)*x
        n = p-1
        a = d*pow(2,-1,p) % p
        return [sum(comb(a+j-1,j)*b[i-j*n] if a else (b[i] if j==0 else 0)
                    for j in range(i//n+1)) % p for i in range(g)]

    def full(mask, cols):
        # Recurrence for [y^(D-j)] C(z,y) rather than separate expansions.
        c = [t for _,t in digits(1,h+1,mask)]
        Q = [1]
        factors = [h]*(d-2*c[-1])
        for i in range(1,h):
            factors.extend([i,-1-i]*(c[i]-c[i-1]))
        for t in factors:
            Q = [(u-t*v)%p for u,v in zip([0]+Q,Q+[0])]
        U = {j:normalize(cols[j]) for j in range(g)}
        b = []
        for j in range(D+1):
            b = [(-x-y)%p for x,y in zip([0]+b,b+[0])]
            b[-1] = (b[-1]+(-1)**j)%p
            b[0] = (b[0]-Q[d-1-j])%p
            if j >= d//2:
                U[j] = normalize([sum(x*y for x,y in zip(b,row))%p for row in zip(*cols)])
        return U

    split = (h+2)//2
    def stage(mask):
        right,left = divmod(mask,1 << (4*(split-1)))
        # At b>h the zero has multiplicity >= floor(d/2) > 2.
        vals = []
        x = y = z = 0
        for (u,v,w),(a,b,c) in zip(part(1,split,left),part(split,h+1,right)):
            s,t,r = a*u, a*v+b*u, a*w+b*v+c*u
            x += s
            y += t
            z += r
            vals.append((s,t,r))
            # A zero triple requires c_b>=3, hence c_j>=3 at j>=b.
            if (s,t,r)==(0,0,0):
                break
        x,y,z = x%p,y%p,z%p
        if not x:
            return 0
        if d==p+1:
            if y or z:
                return 1
            weights = [s for s,t,r in vals if s%p]
            if all(sum(v*pow(i+t,-1,p) for i,v in enumerate(weights))%p==0
                   for t in range(1,len(weights))):
                return 2
            if any(raw(mask)[0][1:]):
                return 3
        elif y or z:
            a = sum(i*s for i,(s,t,r) in enumerate(vals))%p
            b = (x+sum(i*t for i,(s,t,r) in enumerate(vals)))%p
            c = (y+sum(i*r for i,(s,t,r) in enumerate(vals)))%p
            if y:
                if rank([[x,y,z],[a,b,c]],p)==2:
                    return 4
            else:
                f = sum(i*i*s for i,(s,t,r) in enumerate(vals))%p
                j = (2*a+sum(i*i*t for i,(s,t,r) in enumerate(vals)))%p
                k = (2*b-x+sum(i*i*r for i,(s,t,r) in enumerate(vals)))%p
                if rank([[x,y,z],[a,b,c],[f,j,k]],p)==3:
                    return 5
        if d!=p+1:
            columns = raw(mask)
            v = normalize(columns[0])
            if v[:3]!=[x,y,z]:
                raise ArithmeticError(mask,d,p)
            t = next((i for i in range(1,g-2) if v[i]),g-2)
            if rank(columns[:t+1],p)==t+1:
                return 6
            if projection(full(mask,columns),d,p):
                return 7
        raise ArithmeticError('survivor',p,d,mask)

    total = Counter()
    for mask,n in inventory.items():
        total[stage(mask)] += n
    part.cache_clear()
    packed.cache_clear()
    return total


if __name__=='__main__':
    result = Counter()
    for prime in (7,11,13,17,19,23,29):
        pool = patterns(prime)
        tally = Counter()
        for size in [prime+1]+list(range(prime+5,32)):
            tally.update(count(size,prime,pool[size]))
        print('prime',prime,sorted(tally.items()),sum(tally.values()),flush=True)
        result.update(tally)
    print('all',sorted(result.items()),sum(result.values()))
