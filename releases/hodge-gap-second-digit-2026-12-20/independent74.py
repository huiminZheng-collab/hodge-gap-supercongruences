"""Direct independent reconstruction of the even central tests, orders 74 to 80 at three."""
from collections import Counter
from math import comb


def check(test):
    if not test:
        raise ArithmeticError('failed check')


def columns(d):
    # All 2g paired columns. Digit 2 vanishes and the chosen unit lift
    # contributes (1-x^2)^(-b) after removing the Pochhammer denominators.
    g = d//2-1
    b = g+1-27
    w = [[sum(comb(b-1+h,h)*comb(d,i-2*h)*pow(a,d-i+2*h,9)
              for h in range(1+i//2)) % 9
          for i in range(g)] for a in (1,5)]
    mon = [[((w[0][i-j] if i >= j else 0) +
             sum(comb(j,l)*w[1][i-l] for l in range(min(i,j)+1))) % 9
            for i in range(g)] for j in range(d-1)]
    out = mon[:g]
    c = []
    for j in range(d-1):
        c = [(-x-y) % 9 for x,y in zip(c+[0],[0]+c)]
        c[-1] += (-1)**j
        c[0] -= comb(d,j+1)*pow(5,j+1,9)
        if j > g:
            vector = [(5*x if i < g else x) % 9 for i,x in enumerate(c)]
            out.append([sum(x*y for x,y in zip(vector,r)) % 9 for r in zip(*mon)])
    return out


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def pivots(cols):
    piv = []
    echelon = {}
    for i,col in enumerate(cols):
        u = [x % 3 for x in col]
        for j,v in echelon.items():
            u = [(x-u[j]*y) % 3 for x,y in zip(u,v)]
        if any(u):
            j = next(i for i,x in enumerate(u) if x)
            echelon[j] = [x*u[j] % 3 for x in u]
            piv.append(i)
    n = len(piv)
    a = [[x % 3 for x in r] + [int(i==j) for j in range(n)]
         for i,r in enumerate(zip(*(cols[k] for k in piv)))]
    for i in range(n):
        j = next(j for j in range(i,n) if a[j][i])
        a[i],a[j] = a[j],a[i]
        a[i] = [x*a[i][i] % 3 for x in a[i]]
        for j in range(n):
            if j != i:
                a[j] = [(x-a[j][i]*y) % 3 for x,y in zip(a[j],a[i])]
    return piv,[r[n:] for r in a]


def eliminate(rows, n):
    # Eliminate *all* variables together. Extra equations fixing Z to zero
    # are used in a second run for the dimension of the projection.
    dims = []
    for m in (81,27,9,3):
        nxt = []
        while rows:
            r = rows.pop()
            if not r:
                continue
            i = next((k for k in sorted(r,reverse=True) if r[k] % 3),None)
            if i is None:
                nxt.append(r)
                continue
            n -= 1
            u = pow(r[i],-1,m)
            v = [(k,x*u%m) for k,x in r.items()]
            for more in (rows,nxt):
                for w in more:
                    if i not in w:
                        continue
                    t = w[i]
                    for j,x in v:
                        y = (w.get(j,0)-t*x)%m
                        if y:
                            w[j] = y
                        else:
                            w.pop(j,None)
        dims.append(n)
        rows = [{j:x//3 for j,x in w.items()} for w in nxt]
    return dims


def run(d, expected):
    cols = columns(d)
    g = d//2-1
    piv,w = pivots(cols)
    check(len(piv)==g)
    a = [[dot(row,col)%3 for col in cols] for row in w]
    f = [[(-1 if i<g else 1)*row[2*g-1-i]%3 for i in range(2*g)] for row in a]
    # Use the full digit operation on both high and low columns, checking
    # transposition without using it to fill the opposite triangle.
    Uf = [[dot(v,r)%9 for r in zip(*cols)] for v in f]
    check(all(not any(x%3 for x in t) for t in Uf))
    K = [[dot(u,t)//3%3 for t in Uf] for u in w]
    check(all(K[i][j]==K[j][i] for i in range(g) for j in range(g)
              if piv[i]+piv[j]>=2*g))
    pairs = [(i,j) for j in range(g) for i in range(j) if piv[i]+piv[j]>=2*g]
    m = len(pairs)
    print('order',d,'pivots',piv,'pairs',m)
    def N(i,j):
        return [(f[u][i]*a[v][j]-f[v][i]*a[u][j])%3 for u,v in pairs]
    def append(r,z):
        return {i:z*x%81 for i,x in enumerate(r) if z*x%81}
    S = [N(i,i+1) for i in range(g-1)]
    rows=[]
    for i in range(g):
        for j in range(i+1):
            p = piv[j]
            root = min(p,2*g-1-p)
            v = [K[i][t]*(j==u)-K[i][u]*(j==t) for u,t in pairs]
            for l,s in enumerate(S):
                if w[i][l]*cols[p][l+1]%3:
                    v = [x+w[i][l]*cols[p][l+1]*y for x,y in zip(v,s)]
            v += [w[i][l]*cols[p][l]-int(l==root and i==j) for l in range(g)]
            rows.append(append(v,27))
    def dims(width):
        r = eliminate([x.copy() for x in rows], width)
        v = eliminate([x.copy() for x in rows]+[{i:27} for i in range(m)],width)
        print('variables',width,'remaining',r,'image',r[-1]-v[-1],flush=True)
        return r[-1],r[-1]-v[-1]
    check(dims(m+g)==expected)
    # Direct Laurent convolution with true powers of the half-pair product.
    # We include all possible exterior terms to the indicated precision.
    from fractions import Fraction
    def unit(x):
        return x.numerator*pow(x.denominator,-1,81)%81
    # In (4), n=41 for 1/2 mod 81.
    W = [1,0,0,0]
    for h in range(d//2):
        for i in range(1,41):
            W = [(x+i*y)%81 for x,y in zip(W,[0]+W)]
            for k in range(1,4):
                W[k] = (W[k]+i*W[k-1])%81
    print('Laurent mod 81',W)
    def log(x,y):
        if (x+y)%2:
            return 0
        # Product truncated after including each exterior distance.
        q = (x+y)//2
        return unit(Fraction(-(-1)**x*27*comb(x+y,x),q))
    def F(i,j):
        bound = 3 + min(0,i,j)
        return sum((-1)**(d-2-i)*(-3)**a*3**b*W[a]*W[b]*log(g-i+a,g-j+b)
                   for a in range(bound+1)
                   for b in range(bound-a+1))%81
    F3 = {i:{j:F(i,j) for j in range(-3,g)} for i in range(-3,g)}
    check(all(F3[i][j]==F3[j][i] for i in range(-3,g) for j in range(g)))
    old = m+g
    digits = [(i,j) for i in range(-3,g) for j in range(max(i,0),min(g,i+4))]
    extra = {pair:old+h for h,pair in enumerate(digits)}
    width = old+len(digits)
    L={(i,j):{t:3**(j-i)} for (i,j),t in extra.items() if i<0}
    for i in range(g):
        for j in range(i,min(i+5,g)):
            if i==j:
                r = {m+i:1}
            else:
                r = append(N(i,j),3**(j-i-1))
            if (i,j) in extra:
                r[extra[i,j]]=3**max(1,j-i)
            L[i,j]=r
    for i in range(g):
        for j in range(i):
            r=Counter(append([w[u][i]*w[v][j]-w[v][i]*w[u][j] for u,v in pairs],-27))
            for k in range(-3,g):
                for t,x in L.get((k,i),{}).items():
                    r[t]+=F3[k][j]*x
                for t,x in L.get((k,j),{}).items():
                    r[t]-=F3[i][k]*x
            rows.append({i:x%81 for i,x in r.items() if x%81})
    check(dims(width)[1]==0)

if __name__ == '__main__':
    for d,r in [(74,(15,13)),(76,(18,16)),(78,(33,31)),(80,(37,35))]:
        run(d,r)
