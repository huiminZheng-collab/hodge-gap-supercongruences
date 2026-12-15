"""Finite part of the two quadratic tests. Python 3.10+, standard library.

All products use Hamilton coordinates. M=128 detects depth 14 and
M=256 detects depth 16. No choice of a 2-adic parameter is presumed.
"""
from collections import Counter
from math import isqrt

ONE = (1, 0, 0, 0)
INDICES = (8, 16, 32, 64, 128, 512, 1024, 4096, 8192, 32768)
# A star adds the diagonal parity condition.
RAYS = (
    ("33", "32", 1, 1), ("33", "33", 1, 1),
    ("34", "33", 1, 1), ("34", "33*", 1, 1),
    ("35", "33*", 1, 1), ("45", "44", 2, 2),
    ("45", "44", 4, 2), ("45*", "45", 4, 4),
    ("45*", "45", 8, 8), ("45*", "45*", 16, 16),
)
WITNESSES = {113:-190, 353:130, 1217:770, 1777:1250, 4177:-5470,
             45697:44290, 75553:-34750, 339617:580930, 512641:1282}


def require(b, label):
    if not b:
        raise ValueError(label)


def order(label, a):
    b, c = map(int, label[:2])
    return 2**(b+c-2-(a == 1)+int(label.endswith("*")))


def v2(n):
    return (n & -n).bit_length()-1 if n else 100


def prod(x, y, m):
    a,b,c,d = x
    e,f,g,h = y
    return ((a*e-b*f-c*g-d*h)%m, (a*f+b*e+c*h-d*g)%m,
            (a*g-b*h+c*e+d*f)%m, (a*h+b*g-c*f+d*e)%m)


def inv(x):
    a,b,c,d = x
    return (a,-b,-c,-d)


def normal(x, seeds, m):
    # Add a generator exactly when it enlarges the subgroup.
    # The subgroup on termination is invariant under x and s.
    S = {ONE}
    gens = []
    queue = list(seeds)
    for z in queue:
        if z in S:
            continue
        gens.append(z)
        queue.append(prod(prod(x,z,m),inv(x),m))
        queue.append((z[0],z[2],z[1],-z[3]%m))
        L = list(S)
        for h in L:
            for g in gens:
                k = prod(h,g,m)
                if k not in S:
                    L.append(k)
                    S.add(k)
    return S


def project(S, n):
    # At odd depth also keep the parity of the sum of the next
    # three pure bits. For a difference, the scalar bit is zero
    # once all four coordinates agree modulo 2^r, r >= 2.
    m = 2**(n//2)
    return {tuple(t % m for t in h) + ((n%2)*(sum(t//m for t in h[1:])%2),)
            for h in S}


def series(x, y):
    def p(a,b):
        return prod(a,b,256)
    def comm(a,b):
        return p(p(a,b), inv(p(b,a)))
    xx, xy, yx, yy = p(x,x), p(x,y), p(y,x), p(y,y)
    small = lambda h: tuple(t%128 for t in h)
    D = normal(x, [small(comm(x,y))], 128)
    E = normal(x, [small(p(xx,inv(yy)))], 128)
    F = normal(x, [comm(xx,xy),comm(xx,yx),comm(xy,yx)], 256)
    require((len(D),len(E),len(F)) == (256,128,128), "normal closures")
    F14 = {small(z) for z in F}
    require(F14 == D & E and len(F14) == 16, "common subgroup")
    out = []
    for n in range(5,15):
        a,b,c = (project(S,n) for S in (D,E,F14))
        idx = INDICES[n-5]
        r,s,j,k = RAYS[n-5]
        require(len(a)*order(r,1)==len(b)*order(s,2)==idx, ("index",n))
        require(len(a & b)==j and len(c)==k and c <= a & b, ("meet",n))
        out.append((len(a),len(b),len(a & b),len(c)))
    return tuple(out)


def groups():
    results = Counter()
    for d in range(1,256,2):
        for w in range(1,256,2):
            if (25*(2*d*d+2+w*w)-21)%512:
                continue
            t = 2*pow(5,-1,256)%256
            x,y = (t,d+1,d-1,w),(t,d-1,d+1,-w)
            results[series(x,y)] += 1
    require(len(results)==1 and sum(results.values())==256, "parameter coverage")
    print("PARAMETERS,256")
    print("n,index_in_H,D,E,intersection,F")
    for n,row in enumerate(next(iter(results)),5):
        print(n,INDICES[n-5],*row,sep=",")


def coefficient(p):
    # [q^p]D_1, using the signed four-square formula over the integers.
    bound = p//16
    r = [0]*(bound+1)
    r[0] = 1
    for d in range(1,bound+1):
        if d%4:
            for m in range(d,bound+1,d):
                r[m] += 8*d*(-1 if m%2 else 1)
    result = 0
    for x in range(1,isqrt(p)+1,2):
        if (p-x*x)%16:
            continue
        n = (p-x*x)//16
        result += r[n]
        for j in range(1,isqrt(n)+1):
            result += (-2 if j%2 else 2)*r[n-j*j]
    return result


def pair(p,a):
    pairs = []
    for y in range(1,isqrt(p//a)+1):
        x = isqrt(p-a*y*y)
        if x%2 and x*x+a*y*y==p:
            pairs.append((x if x%4==1 else -x,y))
    require(len(pairs)==1, (p,a))
    return pairs[0]


def rays():
    points = {}
    for p,cp in WITNESSES.items():
        require(p%8==1 and all(p%d for d in range(2,isqrt(p)+1)),p)
        require(coefficient(p)==cp,("coefficient",p))
        points[p] = (v2(2*p-cp),pair(p,1),pair(p,2))
        n,u,v = points[p]
        print("POINT",p,cp,n,*u,*v,sep=",")
    for n,row in enumerate(RAYS,5):
        for a in (1,2):
            code = row[a-1]
            b,c = map(int,code[:2])
            star = code.endswith("*")
            coords = set()
            for p,t in points.items():
                if t[0]<n and p!=75553:
                    continue
                x,y = t[a]
                require((x-1)%2**b==y%2**c==0,("lattice",p,n,a))
                bits = ((x-1)//2**b%2,y//2**c%2)
                require(not star or bits[0]==bits[1],("parity",p,n,a))
                if p!=75553:
                    coords.add(bits)
            need = 1 if star else 2
            require(len(coords-{(0,0)})>=need,("rank",n,a))
    print("RAY_TESTS_OK")


if __name__ == "__main__":
    rays()
    groups()
    print("TOWER_OK")
