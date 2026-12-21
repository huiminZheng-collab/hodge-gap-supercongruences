"""Low cases at 5. Only exact integer/rational arithmetic."""
from fractions import Fraction
from math import comb, factorial, prod, gcd
from auxiliary import core, require, units
from sieve import obstruction


def product_poly(v,w,n,mod):
    res = [0]*n
    for i,a in enumerate(v[:n]):
        if a:
            for j,b in enumerate(w[:n-i]):
                res[i+j] += a*b
    return [c%mod for c in res]


def power_poly(v,k,n,mod):
    r = [1]
    while k:
        if k%2:
            r = product_poly(r,v,n,mod)
        v = product_poly(v,v,n,mod)
        k //= 2
    return r


def normalize(t,mod):
    return t.numerator*pow(t.denominator,-1,mod)%mod


def H5(a,m,x,n):
    X = x+core(m,a)[1]
    d = 2*a + X
    require(2*n<d and n<=100, (a,m,x,n,d))
    exp = (-d*pow(2,-1,125))%125
    unit = [(-1)**(i//4)*comb(exp,i//4)%5 if i%4==0 else 0 for i in range(n)]
    H = [[0]*n for _ in range(n)]
    for b in range(5):
        # (1-(T+b)^4)^a times ((T+b+1)(T+b+2)/2)^X.
        full = [((i==0)-comb(4,i)*b**(4-i))%5 for i in range(5)]
        half = [3*(b+1)*(b+2),3*(2*b+3),3]
        v = product_poly(power_poly(full,a,n,5),power_poly(half,X,n,5),n,5)
        v = product_poly(v,unit,n,5)
        for j in range(n):
            for i,c in enumerate(v):
                H[i][j] = (H[i][j]+c)%5
            v = [(b*t+s)%5 for t,s in zip(v,[0]+v)]
    return H


def determinant(H,p):
    n = len(H)
    V = [r[:] for r in H]
    d = 1
    for j in range(n):
        i = next((i for i in range(j,n) if V[i][j]),None)
        if i is None:
            return 0
        if i!=j:
            V[i],V[j] = V[j],V[i]
            d = -d
        d = d*V[j][j]%p
        t = pow(V[j][j],-1,p)
        for i in range(j+1,n):
            if V[i][j]:
                s = t*V[i][j]%p
                V[i] = [(x-s*y)%p for x,y in zip(V[i],V[j])]
    return d%p


def positive(m):
    r = units(m)
    phi = len(r)
    primes = [i for i in range(2,m+1) if m%i==0 and all(i%j for j in range(2,i))]
    M = m**phi*prod(p**(phi//(p-1)) for p in primes)
    L,t = divmod(pow(M,4*5**6,5**9)-1,5**7)
    require(not t,m)
    J = m**3 // prod(p**3 for p in primes)*prod(p**3-1 for p in primes)
    R = sum(m*pow(i,-1,25) for i in r if i%5)-phi
    return L, (J-phi)%25, R%25


def third():
    rows = {m:positive(m) for m in [2,3,4,29,46,52]}
    print('L, T3, R mod 25',rows)
    for m in (29,46,52):
        a,X,W = core(m,1)
        Q = [1]
        for i in units(m):
            if i%5==0:
                c = i//5*pow(m,-1,125)
                Q = [(u*c+v)%125 for u,v in zip(Q+[0],[0]+Q)]
        def vals(u,v,y):
            return tuple((r+(5*u-X)*b+y*c+(5*v-W-y)*d)%25
                         for r,b,c,d in zip(rows[m],rows[2],rows[3],rows[4]))
        require(a==5 and Q[0]%5==Q[2]%5==0 and Q[3]%25!=0,(m,Q))
        sols = [(u,v,y) for u in range(5) for v in range(5) for y in range(25)
                if vals(u,v,y)[:2]==(0,0)]
        require(sols and {vals(*t)[2] for t in sols}=={20} and
                all(v==0 and (u-y)%5==0 for u,v,y in sols), (m,sols))
        obstruction2 = (Q[2]+5*20*Q[1])%125
        require(obstruction2,(m,Q))
        print('third digit',m,Q,len(sols),vals(0,0,0),obstruction2)


def tiny():
    # A(n) for 19 O2 + 3 O12, then the derivative at 0 of the degree 4 interpolant.
    A = [Fraction(1)]
    for i in range(24):
        A.append(A[-1]*Fraction(2*i+1,2*i+2)**19*
                 Fraction(prod(12*i+j for j in (1,5,7,11)),(12*i+12)**4)**3)
    values = [sum(A[5*n+b] for b in range(5))/A[n] for n in range(5)]
    deriv = sum(c*v for c,v in zip((-25,48,-36,16,-3),values))/12
    print('x=19 derivative mod 3125',normalize(deriv,3125))
    require(normalize(deriv,3125)==625,deriv)


def zero():
    for a in (3,4,5):
        for k in (0,a):
            m = 12 if k else 6
            for ph in range(4):
                x,edges,labels = obstruction(a,k,ph)
                if not labels:
                    continue
                if a==5:
                    T = 6*x + 5*(180 if m==6 else 1452)
                    require(T%25==0 and T%125!=0 and x>=125,(m,x,T))
                    print('a=5',m,ph,x,T)
                    continue
                x += (ph-x)%4 * 5**a
                if x==19:
                    require(m==12 and a==3 and ph==3,x)
                    tiny()
                    x += 4*5**a
                n = 100 if a==4 or (m,ph)==(6,1) else 78 if (m,ph)==(12,3) else 50
                require(x>=n and n<=5**a,(m,a,x,n))
                H = H5(a,m,x,n)
                row = next((i for i in range(n) if H[i][0] and H[i][1]),None)
                d = determinant(H,5)
                require(H[0][:2]==[1,0] and row and d,(a,m,x,n,row,d))
                print('enlarged block',a,m,ph,x,n,d,row)


if __name__=='__main__':
    third()
    zero()
    print('PASS')
