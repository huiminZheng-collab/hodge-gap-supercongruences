"""Independent sample checks of the central linear systems.

Use unreduced row variables for Z, the ungrouped shear series and
successive inverse images of lattices. No other computation is imported.
"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import comb


def check(ok, *why):
    if not ok:
        raise ArithmeticError(why)


def reduce(x,m):
    return x.numerator*pow(x.denominator,-1,m)%m


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def mix(columns,v):
    return [dot(r,v) for r in zip(*columns)]


def relations(columns,p):
    """Return kernel vectors and a complementary subset of column indices."""
    pivots = {}
    rel,ind = [],[]
    for j,col in enumerate(columns):
        x = [t%p for t in col]
        v = [int(i==j) for i in range(len(columns))]
        while any(x):
            k = max(i for i,t in enumerate(x) if t)
            if k not in pivots:
                a = pow(x[k],-1,p)
                pivots[k] = [t*a%p for t in x],[t*a%p for t in v]
                ind.append(j)
                break
            y,z = pivots[k]
            v = [(a-x[k]*b)%p for a,b in zip(v,z)]
            x = [(a-x[k]*b)%p for a,b in zip(x,y)]
        else:
            rel.append(v)
    return rel,ind


def span(columns,p):
    return [columns[j] for j in relations(columns,p)[1]]


def lift(images,nkeep,p):
    # At step k the columns generate the inverse image of p^k.
    # Record each image divided by p^k and the requested source residues.
    source = [[int(i==j) for i in range(nkeep)] for j in range(len(images))]
    for k in range(3):
        null,ind = relations(images,p)
        new = [mix(images,v) for v in null]
        check(all(not x%p for a in new for x in a),'inverse image',k)
        images = [[x//p % p**(2-k) for x in a] for a in new]+[images[i] for i in ind]
        source = [[x%p for x in mix(source,v)] for v in null]+[[0]*nkeep for _ in ind]
    return span(source,p)


def convolution(f,h,n,m):
    return [sum(f[i]*h[j-i] for i in range(max(0,j-len(h)+1),min(j+1,len(f))))%m
            for j in range(n)]


@lru_cache(None)
def choose(x,k):
    return Q(1) if not k else choose(x,k-1)*(x+1-k)/k


def digits(p,d,counts,shifts):
    g,D,m = (d-1)//2,d-2,p*p
    roots = []
    for i,(a,t) in enumerate(zip(counts,shifts)):
        for j in range(a):
            x = -i+p*(1 if j else t+1-a)
            roots.extend([x,1-x])
    half = pow(2,-1,m)
    while d-len(roots)>=2:
        roots.extend([half+p,half-p])
    if len(roots)<d:
        roots.append(half)
    check(len(roots)==d)
    poly = [1]
    for a in roots:
        poly = [(a*x+y)%m for x,y in zip(poly+[0],[0]+poly)]
    # Any common lift of the leading unit works. Add a deliberate pX
    # perturbation to the truncated rational binomial lift.
    weight = [reduce(choose(Q(-d,2),i//(p-1))*(-1)**(i//(p-1)),m)
              if i%(p-1)==0 else 0 for i in range(g)]
    for a in roots:
        for j in range(1,(a-1)%p+1):
            weight = convolution(weight,[1,pow(j,-1,m)],g,m)
    weight[1] += p
    values = [[0]*g for _ in range(D+1)]
    for b in range(p):
        for j in range(D+1):
            h = [comb(j,i)*b**(j-i)%m for i in range(min(g,j+1))]
            y = convolution(weight,h,g,m)
            values[j] = [(u+v)%m for u,v in zip(values[j],y)]
        if b+1==p:
            continue
        top = [sum(poly[j]*comb(j,i)*b**(j-i) for j in range(i,d+1))%m for i in range(g)]
        den = [comb(d,i)*(b+1)**(d-i)%m for i in range(g)]
        rhs = convolution(weight,top,g,m)
        weight = []
        for i,t in enumerate(rhs):
            weight.append((t-dot(den[1:i+1],weight[::-1]))*pow(den[0],-1,m)%m)
    C = []
    columns = values[:g]
    for j in range(D+1):
        C = [(-x-y)%m for x,y in zip([0]+C,C+[0])]
        C[-1]+=(-1)**j
        C[0]-=poly[d-1-j]
        if j>=d//2:
            q = [x*half if i<g else x for i,x in enumerate(C)]
            columns.append([v%m for v in mix(values[:j+1],q)])
    return columns


def first(d,p,U):
    # Use all entries of Z of the indicated symmetry type.
    g,eta = (d-1)//2,(-1)**(d-1)
    entries = [(i,j) for i in range(g) for j in range(i+(eta<0),g)]
    shapes = []
    for a,b in entries:
        forms = [[(x[a]*y[b]+eta*x[b]*y[a])%p for y in U] for x in U]
        shapes.append([x for i,row in enumerate(forms) for x in row[:2*g-i]])
    basis = []
    for v in relations(shapes,p)[0]:
        Z = [[0]*g for _ in range(g)]
        for (a,b),z in zip(entries,v):
            Z[a][b] = (Z[a][b]+z)%p
            Z[b][a] = (Z[b][a]+eta*z)%p
        N = [[eta*dot(U[-1-i],mix(zip(*Z),y))%p for y in U] for i in range(g)]
        basis.append((Z,N))
    return basis


@lru_cache(None)
def H(x,y,p):
    s = Q(0)
    t = x
    u = 0
    while t>0:
        r = (y+t)/(p-1)
        if r.denominator==1:
            r = int(r)
            s -= (-1)**(u+r)*choose(t,u)*choose(-t,r)/t
        u+=1
        t-=p-1
    return s


def saturated(d,p,basis,P1):
    g,D = (d-1)//2,d-2
    m = len(basis)
    series = [1,P1,Q(P1**2,2)]
    def coeff(i,j):
        return (-1)**(D-i)*sum(
            (-p)**u*p**v*series[u]*series[v]*H(Q(D,2)-i+u,Q(D,2)-j+v,p)
            for u in range(3) for v in range(3-u))
    F = {(i,j):coeff(i,j) for i in range(-2,g) for j in range(-2,g)
         if i>=0 or j>=0}
    coords = [(i,j) for i in range(g) for j in range(g)]
    variables = [(a,b) for b in range(g) for a in range(b-2,b)]
    def column(z=None,diag=None,ext=None):
        if z is not None:
            Z,N = basis[z]
        # Coefficients of L_1 before the commutator is taken.
        def coeffs(j):
            if diag is not None:
                return {j:1} if j==diag else {}
            if ext is not None:
                i,b = ext
                return {i:p**(j-i)} if b==j else {}
            return {i:p**(j-i-1)*N[i][j] for i in range(max(0,j-3),j)}
        L = [coeffs(j) for j in range(g)]
        vals = []
        for i,j in coords:
            t = sum(x*F[a,j] for a,x in L[i].items())-sum(x*F[i,a] for a,x in L[j].items())
            if z is not None:
                t -= Z[i][j]
                t -= sum(F[i,a]*p**(D-a-b-1)*N[a][-1-b]*F[b,j]
                         for a in range(max(0,g-3),g) for b in range(max(0,g-3),g))
            vals.append(reduce(p*p*t,p**3))
        return vals
    images = [column(z=i) for i in range(m)]+[column(diag=i) for i in range(g)]
    images += [column(ext=pair) for pair in variables]
    return lift(images,m+g,p)


def verify(p,d,counts):
    g = (d-1)//2
    V = digits(p,d,counts,[0]*len(counts))
    U = [[x%p for x in row] for row in V]
    basis = first(d,p,U)
    m = len(basis)
    P1 = reduce(-Q(d,8)+sum(n*Q((2*i+1)**2,4) for i,n in enumerate(counts)),p)
    sols = []
    for t in range(p):
        sols.extend(saturated(d,p,basis,P1+p*t))
    sols = span(sols,p)
    # Eliminate the unknown higher lifts of each low column by taking all
    # annihilators of the preceding truncated digit columns.
    constraints = [relations([[U[t][k] for t in range(j)] for k in range(g-1)],p)[0]
                   for j in range(g)]
    def image(v):
        diag = v[m:]
        def n(i,j):
            return sum(t*N[i][j] for t,(_,N) in zip(v,basis))
        result = []
        for j in range(g):
            diff = [sum(n(a,j)*V[a][i] for a in range(j))
                    -p*((diag[i]-diag[j])*U[j][i]+n(i,i+1)*U[j][i+1]) for i in range(g-1)]
            check(not any(x%p for x in diff),'leading')
            result.extend(dot(diff,y)//p % p for y in constraints[j])
        return result
    trials,remain,dimension = 0,0,0
    for shifts in product(*(range(p) if t else [0] for t in counts)):
        trials+=1
        V = digits(p,d,counts,shifts)
        check(U==[[x%p for x in row] for row in V])
        kernel = relations([image(v) for v in sols],p)[0]
        if any(any(x%p for x in mix(sols,v)[:m]) for v in kernel):
            remain+=1
        dimension = max(dimension,len(kernel))
    print(p,d,counts,m,len(sols),trials,remain,dimension,flush=True)
    check(trials and not remain and any(any(v[:m]) for v in sols),'unexpected outcome')


if __name__=='__main__':
    print('p d counts Zdim saturated trials left maxdim')
    for data in [(3,24,(0,)),(3,26,(0,)),(3,11,(1,)),(3,29,(1,)),
                 (5,15,(0,5)),(5,27,(1,0)),(7,35,(0,7,7))]:
        verify(*data)
