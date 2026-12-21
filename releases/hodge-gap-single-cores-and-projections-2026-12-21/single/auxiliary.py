"""Independent alternate-prime and a=2 checks for the single-orbit argument.

Python 3.10+ standard library.  No upstream data, code, or certificate inputs.
Use full residue periods, including low exponents.  Evaluate (1) of framework.md
at n <= p-1, where the common output multiplier is one.  First try H_2, then
test every needed invertible leading block by the conjugation equations.
"""
from functools import cache
from itertools import product
from math import comb, gcd
from sieve import census


def require(test, detail):
    if not test:
        raise ArithmeticError(detail)


@cache
def units(m):
    return tuple(i for i in range(1, m) if gcd(i, m) == 1)


def core(m, k):
    p = 5
    r = [i * pow(m, -1, p) % p for i in units(m)] * k
    a, X, W = r.count(0), r.count(3), r.count(4)
    require(len(r) == 2 * a + X + 2 * W, (m, k, r))
    return a, X, W


# Pack F_p[T]/T^n elements into integers, using enough spacing to multiply
# the four reduced orbit factors as ordinary integers, with no carries.
BITS = 32
BASE = 1 << BITS
MASK = BASE - 1


def reduce_pack(value, p, n):
    return sum((((value >> (BITS*i)) & MASK) % p) << (BITS*i) for i in range(n))


@cache
def digits(p, n, m, k):
    # Direct multiplication in (F_p[T]/T^n)^p of translated linear factors.
    require(m % p and 2 <= n <= p-1 and comb(n+2, 3)*(p-1)**4 < BASE,
            (p, n, m, k))
    terms = []
    for i in units(m):
        terms.extend(range(1, (i * pow(m, -1, p) - 1) % p + 1))
    res = [1] * p
    for h in terms * k:
        inv = pow(h, -1, p)
        for b in range(p):
            linear = ((1 + b * inv) % p) + BASE * inv
            res[b] = reduce_pack(res[b]*linear, p, n)
    return tuple(res)


@cache
def powers(p, n, m):
    D = digits(p, n, m, 1)
    tab = [(1,) * p]
    for _ in range(p*(p-1) + 10):
        tab.append(tuple(reduce_pack(a*b, p, n) for a,b in zip(tab[-1], D)))
    return tab


def inverse_square(H, n, p):
    rows = [r[:n] + [int(j == i) for j in range(n)] for i,r in enumerate(H[:n])]
    for i in range(n):
        j = next((j for j in range(i,n) if rows[j][i]), None)
        if j is None:
            return None
        rows[i], rows[j] = rows[j], rows[i]
        s = pow(rows[i][i], -1, p)
        rows[i] = [(v*s) % p for v in rows[i]]
        for j in range(n):
            if i != j and rows[j][i]:
                u = rows[j][i]
                rows[j] = [(c-u*d) % p for c,d in zip(rows[j], rows[i])]
    return [r[n:] for r in rows]


def passes(H, n, inv, p):
    # Test every binary continuation.  For i>=j, require
    # sum_t (H^-1)_it chi_t H_tj = [i=j] chi_i.
    equations = []
    for i in range(n):
        for j in range(i+1):
            row = [(inv[i][t]*H[t][j] - (t==i==j)) % p for t in range(n)]
            if any(row):
                equations.append(row)
    for tail in product((0,1), repeat=n-2):
        active = [0] + [j+2 for j,v in enumerate(tail) if v]
        if all(sum(row[t] for t in active) % p == 0 for row in equations):
            return True
    return False


class Block:
    def __init__(self, p, m, k):
        n = min(10, p-1)
        self.p, self.n, self.per, self.d = p,n,p*(p-1),k*len(units(m))
        self.C = digits(p,n,m,k)
        self.X, self.Y, self.Z = (powers(p,n,h) for h in (2,3,4))
        self.live = []
        prev = set(range(p))
        for table in (self.X,self.Y,self.Z):
            good = {b for b,v in enumerate(table[1]) if v & MASK}
            require(good <= prev, (p, good, prev))
            require(all(table[self.per][b] == 1 for b in good), (p, good))
            require(all(table[10][b] == 0 for b in set(range(p))-good), (p,good))
            prev = good
            self.live.append(tuple(sorted(good)))
        self.live.insert(0,tuple(range(p)))
        self.hist = [0] * (n+1)

    def excluded(self, x, y, z):
        p = self.p
        n = min(self.n,(self.d+x+2*y+2*z-1)//2)
        require(n >= 2, (self.d,x,y,z))
        # For a large variable only the unit shifts of that orbit survive.
        # Vanishing sets grow from O_2 to O_3 to O_4, as checked above.
        live = self.live[3 if z>=10 else 2 if y>=10 else 1 if x>=10 else 0]
        A,B,C,D = self.X[x], self.Y[y], self.Z[z], self.C
        h00 = h01 = h10 = h11 = 0
        coeff = []
        for b in live:
            v = A[b]*B[b]*C[b]*D[b]
            if v:
                coeff.append((b,v))
                u, w = v & MASK, (v >> BITS) & MASK
                h00 += u
                h01 += b*u
                h10 += w
                h11 += b*w+u
        if h10%p and (h00*h11-h01*h10)%p:
            self.hist[2] += 1
            return True
        # The only other size-two case would require h00=0 and h10=0,
        # which makes that block singular.
        if n > 2:
            H = [[0]*n for _ in range(n)]
            for b,v in coeff:
                col = [((v >> (BITS*i)) & MASK) % p for i in range(n)]
                for j in range(n):
                    for i in range(n-1,-1,-1):
                        H[i][j] += col[i]
                        col[i] = (b*col[i] + (col[i-1] if i else 0)) % p
            H = [[v%p for v in r] for r in H]
            require([H[0][:2],H[1][:2]] == [[h00%p,h01%p],[h10%p,h11%p]], H)
            for s in range(3,n+1):
                inv = inverse_square(H,s,p)
                if inv is None:
                    continue
                if h10%p or not passes(H,s,inv,p):
                    self.hist[s] += 1
                    return True
        self.hist[0] += 1
        return False


def test_small(m,k):
    # No phase cut even if y+z>=4.  Include ALL x >= 10 residue classes.
    p = 13 if m%11==0 else 11
    main = Block(p,m,k)
    alt = Block(5,m,k)
    misses = []
    _,X,W = core(m,k)
    for y,z in product(range(10),repeat=2):
        for x in range(10+main.per):
            if x+2*y+2*z+main.d<5:
                continue
            if not main.excluded(x,y,z):
                misses.append((x,y,z))
                xs = ([x] if x<10 else
                      [t for t in range(10,30) if (t-x)%gcd(main.per,20)==0])
                require(all(alt.excluded(t,y,z) for t in xs), (m,k,x,y,z,xs))
    print('small',m,k,p,'total',sum(main.hist) ,
          'survivors',misses,'p5 tests',sum(alt.hist),flush=True)


def phase(m,k):
    # All 20 x 20 pairs, not just one representative per 100 triples.
    _,X,W = core(m,k)
    require(digits(5,4,3,1)==digits(5,4,4,1),m)
    block = Block(5,m,k)
    for x,w in product(range(20), range(4,24)):
        ok = (x+X)%5 == (w+W)%5 == 0 and (x+w+X+W)%4 == 2
        require(block.excluded(x,0,w) != ok, (m,k,x,w))
    require(block.hist[0]==4, (m,k,block.hist))


def test_large(a,m,k):
    # a=5 uses only 5|X,W and the auxiliary prime 11.  No phase assumption.
    p = 7 if m%11==0 else 11
    main = Block(p,m,k)
    q = 13 if p==7 else 23
    _,X,W = core(m,k)
    per = main.per
    for high_z in (True,False):
        main.hist = [0] * (main.n+1)
        alt = None
        rem = []
        ys = range(per) if high_z else range(10,10+per)
        zs = range(10,10+per) if high_z else range(10)
        for y,z in product(ys,zs):
            if p==11 and (y+z+W)%5:
                continue
            for x in range((-X)%5,per,5) if p==11 else range(per):
                if a==2 and (x+y+z+X+W)%2:
                    continue
                if main.excluded(x,y,z):
                    continue
                rem.append((x,y,z))
                if alt is None:
                    alt = Block(q,m,k)
                g = gcd(per,alt.per)
                def lifts(c,low):
                    return range(low+(c-low)%g,low+alt.per,g)
                for u,v,w in product(lifts(x,0),lifts(y,0 if high_z else 10),
                                     lifts(z,10) if high_z else [z]):
                    if a==2 and (u+v+w+X+W-2)%gcd(alt.per,4):
                        continue
                    require(alt.excluded(u,v,w),(a,m,k,x,y,z,q,u,v,w))
        expected = (per**3 if high_z else 10*per**2)//(25 if p==11 else 1)//(2 if a==2 else 1)
        require(sum(main.hist)==expected,(m,k,high_z,sum(main.hist),expected))
        print('large',a,m,k,'z>=10' if high_z else 'y>=10,z<10',
              'p',p,'tests',expected,'remain',len(rem),'q',q,'tests',
              sum(alt.hist) if alt else 0,flush=True)


def test_five():
    for m in (29,46,52):
        _,X,W = core(m,1)
        main = Block(11,m,1)
        for x,y,z in product(range(120), range(10), range(10)):
            if (x+X)%5 or (y+z+W)%5:
                continue
            require(main.excluded(x,y,z),(5,m,x,y,z))
        print('small',5,m,1,'p11',sum(main.hist),flush=True)
        test_large(5,m,1)

def small_w():
    for m in (6,12):
        for k in range(3,6):
            main = Block(11,m,k)
            yz = [(0,0)] if k!=5 else [(0,0),(0,1),(1,0)]
            for x,(y,z) in product(range(120),yz):
                require(main.excluded(x,y,z), (m,k,x,y,z))
            print('W=0 and selected W=1',m,k,'p11',sum(main.hist),flush=True)


if __name__=='__main__':
    cases = [(m,k) for a,m,k in census() if a==2]
    require(len(cases)==13,cases)
    small_w()
    test_five()
    for m,k in cases:
        phase(m,k)
    print('phase checks',len(cases)*400,flush=True)
    for m,k in cases:
        test_small(m,k)
        test_large(2,m,k)
    print('Auxiliary checks passed.')
