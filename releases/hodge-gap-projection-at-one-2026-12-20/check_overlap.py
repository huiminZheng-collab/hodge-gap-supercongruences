"""Check the paired matrix construction with exact rational entries.

Inputs are the correction modulo p, and a second lift differing by a
dense multiple of p.  This tests matrices, not hypergeometric congruences.
Python 3.10+, standard library only.
"""
from fractions import Fraction as Q
from math import comb


p, d, g = 7, 60, 29
D, w = d-2, d-1
J = {2, 8, 14, 20, 26}
C = set(range(g)) - J - {1}


def require(t, *why):
    if not t:
        raise ArithmeticError(why)


def residue(z, m=p):
    return z.numerator * pow(z.denominator, -1, m) % m


def binomial(n, k):
    return comb(n,k) if n>=0 else (-1)**k*comb(-n+k-1,k)


def polar(a,b):
    if (a,b)==(8,8):
        return -1
    return int({a,b}=={1,15})


def correction(a,b):
    # P_1 and V_1 vanish mod p, so m=t=0 suffices through S mod p.
    q,r = divmod(D-a-b,p-1)
    if r:
        return Q(0)
    u_max = (g-1-b)//(p-1)
    require(0<=u_max<q, a,b)
    total = sum((-1)**u * comb(q,u) * binomial(b-d//2+p*u,q-1)
                for u in range(u_max+1))
    entry = Q((-1)**(D-a+q)*total, q)
    return Q(residue(p*entry,p*p),p)


def vector(i):
    return {i:Q(1)}


def e(i):
    return vector(i)


def f(i):
    return vector(D-i)


def plus(*terms):
    v = {}
    for c,x in terms:
        if c:
            for j,t in x.items():
                v[j] = v.get(j,0)+c*t
    return {j:t for j,t in v.items() if t}


def dot(v,y):
    return sum(t*y.get(i,0) for i,t in v.items())


def symplectic(x,y):
    return sum((1 if i<g else -1)*v*y.get(D-i,0) for i,v in x.items())


def transform(cols,v):
    return plus(*((t,cols[i]) for i,t in v.items()))


def integral(x):
    return all(y.denominator % p for y in x.values())


def reduce_vector(x):
    return {i:residue(t) for i,t in x.items() if residue(t)}


def P(x):
    y = {i:q for i,q in x.items() if min(i,D-i) in C}
    y[1] = x.get(3,0)*Q(1,p*p)
    y[D-3] = y.get(D-3,0)+x.get(D-1,0)*Q(1,p*p)
    return {i:q for i,q in y.items() if q}


def table():
    cols = {i:vector(i) for i in range(D+1) if i!=g}
    cols[0] = {0:1,3:-1,1:-1}
    cols[1] = {D-1:1,D-3:-1}
    cols[D-1] = {1:-1}
    cols[3] = {15:-1}
    cols[D-3] = {D-15:-1}
    cols[15] = {3:1,1:1}
    cols[D-15] = {D-3:1,D:1}
    return cols


def check(dense):
    S = [[correction(a,b)+p*dense*(a+b+1) for b in range(g)]
         for a in range(g)]
    for a in range(g):
        for b in range(g):
            require(S[a][b]==S[b][a], 'symmetry', a,b)
            require(residue(p*S[a][b])==polar(a,b)%p,'pole',a,b)
            require((a+b-4)%6==0 or not residue(S[a][b]),'support',a,b)
    u = {i:e(i) for i in C}
    u[3] = {3:Q(1),1:Q(1)}
    ell = {i:p*sum(x*S[j][1] for j,x in y.items()) for i,y in u.items()}
    # N = 1+e_15 c^t in the ordinary low basis.
    c = {i:(int(i==15)-t)/ell[15] for i,t in ell.items()}
    c = {i:t for i,t in c.items() if t}
    require(integral(c) and not reduce_vector(c),'basis change')
    cinv = {i:-t/(1+c.get(15,0)) for i,t in c.items()}

    def low(y):
        return plus((1,y),(dot(c,y),e(15)))

    def high(y):
        return plus((1,y),(y.get(15,0),cinv))

    def form(x,y):
        return sum(t*z*S[i][j] for i,t in x.items() for j,z in y.items())

    def split(i):
        a = u.get(i,{})
        return a,plus((1,e(i)),(-1,a))

    def cross(i,j):
        a,b = split(i)
        r,s = split(j)
        def block(x,y):
            return (form(low(x),y)-Q(x.get(15,0)*y.get(1,0),p))/p
        return block(a,s)+block(r,b)

    Z = [[cross(i,j) for j in range(g)] for i in range(g)]
    require(all(t.denominator % p for row in Z for t in row),'integral Z')
    require(all(Z[i][j]==Z[j][i] for i in range(g) for j in range(g)), 'Z')

    def apply(Qmat,y):
        return {i:sum(Qmat[i][j]*t for j,t in y.items()) for i in range(g)}

    M0, M, B = {}, {}, {}
    for i,v in table().items():
        x = {a:t for a,t in v.items() if a<g}
        y = {D-a:t for a,t in v.items() if a>g}
        x,y = low(x),high(plus((1,y),(-1,apply(Z,x))))
        M0[i] = x | {D-a:t for a,t in y.items()}
        require(integral(M0[i]), 'M0', i)
        out = plus((p,y),(1,apply(S,x)))
        M[i] = x | {D-a:t for a,t in out.items()}
        B[i] = {a:t*p**a for a,t in M[i].items()}
        require(integral({a:t/Q(p**min(a,g)) for a,t in B[i].items()}), 'row', i)
    for i in B:
        require(P(B[i])==transform(B,P(vector(i))), 'projection',i)
        require(B[i].get(0,0)==int(i==0), 'unit row',i)
        for j in B:
            target = (1 if i<g else -1)*int(i+j==D)
            require(symplectic(M0[i],M0[j])==target,'M0 pairing',i,j)
            require(symplectic(B[i],B[j])==p**w*target,'B pairing',i,j)
    # In the W quotient S'_{11}=S_{11}, as N fixes e_1 and Z is cross-block.
    y = {D-1:Q(1),D-3:-Q(1,p*p)}
    require(B[1]==plus((p**D,y)),'W quotient first')
    second = {i:z for i,z in transform(B,y).items() if D-i not in J}
    require(second==plus((-p,e(1)),(-p**(D-1)*S[1][1],y)), 'W quotient second')
    lifts = [{D-3:1,15:p*p},{D-3:1,D-1:-p*p}]
    for i,x in enumerate(lifts):
        require(P(x)==(x if i==0 else {}),'lift factor')
        y = transform(M,x)
        require(integral({j:t/Q(p*p) for j,t in y.items()}),'lift precision')
    require(reduce_vector(M0[1])=={D-1:1,D-3:p-1},'R first')
    require(reduce_vector(M0[D-3])=={D-15:p-1},'R second')
    require(reduce_vector(plus((Q(1,p),B[0]),(-Q(1,p),e(0))))=={1:p-1},'error')
    print('dense',dense,'columns',len(B),'pair checks',2*len(B)**2,
          'projection checks',len(B),'W quotient columns 2',
          'K2 lifts',len(lifts),'error / p = -e1 mod p')


if __name__=='__main__':
    require(not residue(-Q(60,8)+Q(11,36)), 'P1')
    jets = []
    for b in range(p):
        x,y = 1,0
        for j in [3]*38+[2,4]*11:
            for a in range(1,j+1):
                t = pow(a,-1,p)
                x,y = x*(1+t*b)%p,(y*(1+t*b)+x*t)%p
        jets.append((x,y))
    require(jets==[(1,0),(2,5),(5,1)]+[(0,0)]*4,'jets')
    print('actual q0(1), q1(1), q0(z)',sum(x for x,y in jets)%p,
          sum(y for x,y in jets)%p,sum(b*x for b,(x,y) in enumerate(jets))%p)
    for dense in (0,1):
        check(dense)
