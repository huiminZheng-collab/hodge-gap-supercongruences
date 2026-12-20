"""Independent digit matrices at t=-1. Standard library Python >=3.10.
Read smooth.out from PARI/GP. Entries and det(1-TB) are low-degree first.
"""
from math import comb, factorial, gcd
from pathlib import Path
from ast import literal_eval

def ensure(ok, tag):
    if not ok:
        raise ArithmeticError(tag)

def strip(n, p):
    e = 0
    while n % p == 0:
        n //= p
        e += 1
    return e, n

def product(a, b, mod):
    z = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            z[i+j] = (z[i+j]+x*y) % mod
    return z

def digits(al, p, prec):
    d = len(al)
    mod = p**prec
    big = mod*p**strip(factorial(prec-1), p)[0]
    pairs = [(0,1)]
    val, unit = 0, 1
    for n in range(1, p*prec):
        vn, un = strip(n,p)
        num, den = 1, un**d
        val -= d*vn
        for a,b in al:
            ex, ux = strip((n-1)*b+a,p)
            val += ex
            num *= ux
            den *= b
        unit = unit*num*pow(den,-1,big) % big
        pairs.append((val,unit))
    # Interpolate (U x^j)(k) on k=0..prec-1 with factorial guard.
    # Higher terms vanish mod p^prec after monic division by the node polynomial.
    vals = [[0]*prec for _ in range(d)]
    for k in range(prec):
        va,ua = pairs[k]
        inv = pow(ua,-1,big)
        for b in range(p):
            n = p*k+b
            vn,un = pairs[n]
            ensure(vn>=va,(al,p,k,b))
            t = (-1)**b*pow(p,vn-va,big)*un*inv % big
            for j in range(d):
                vals[j][k] = (vals[j][k]+t) % big
                t = t*n % big
    q = [1]
    for a,b in al:
        q = product(q,[a*pow(b,-1,mod),1],mod)
    rels = []
    for n in range(prec-d):
        v = product(q,[comb(n,j) for j in range(n+1)],mod)
        v[-1] += 1
        rels.append(v)
    cols = []
    for v in vals:
        poly, f = [1], [0]*prec
        for j in range(prec):
            ex,u = strip(factorial(j),p)
            ensure(v[0] % p**ex == 0, 'difference')
            c = (v[0]//p**ex)*pow(u,-1,mod)%mod
            for l,x in enumerate(poly):
                f[l] = (f[l]+c*x)%mod
            poly = product(poly,[-j,1],mod)
            v = [(y-x)%big for x,y in zip(v,v[1:])]
        ensure(all(z%p**i == 0 for i,z in enumerate(f)), 'U row')
        for rel in reversed(rels):
            c = f.pop()*pow(2,-1,mod)%mod
            for i,x in enumerate(rel[:-1]):
                f[i] = (f[i]-c*x)%mod
        ensure(all(z%p**i == 0 for i,z in enumerate(f)), 'B row')
        cols.append(f)
    return [list(row) for row in zip(*cols)]

def mult(A,B):
    return [[sum(x*y for x,y in zip(a,b)) for b in zip(*B)] for a in A]

def characteristic(B):
    d = len(B)
    power = [[int(i==j) for j in range(d)] for i in range(d)]
    c,tr = [1],[0]
    for i in range(1,d+1):
        power = mult(power,B)
        tr.append(sum(power[j][j] for j in range(d)))
        s = -sum(c[i-j]*tr[j] for j in range(1,i+1))
        ensure(s%i==0, 'Newton')
        c.append(s//i)
    return c

def check():
    lines = Path(__file__).with_name('smooth.out').read_text('ascii').strip().splitlines()
    ensure(lines[-1]=='END '+str(len(lines)-1) and len(lines)>1, 'GP log')
    ordinary = nonsplit = signs = 0
    for line in lines[:-1]:
        den,p,c = literal_eval(line)
        al = [(a,b) for b in den for a in range(1,b) if gcd(a,b)==1]
        d = len(al)
        prec = d*(d-1)//2+5
        mod = p**prec
        B = digits(al,p,prec)
        exp = [x%mod for x in c]
        got = [x%mod for x in characteristic(B)]
        ensure(exp==got, (den,p,exp,got))
        ensure(strip(got[-1],p)[0]==prec-5, 'determinant')
        ordinary += int(B[0][0]%p!=0)
        nonsplit += int(any(p%b!=1 for b in den))
        if all(b==2 for b in den) and d%2:
            J = [[0 if i>j else comb(j,i)*(-1)**j*pow(2,i-j,mod)%mod
                  for j in range(d)] for i in range(d)]
            ensure(all((x-y)%mod==0 for a,b in zip(mult(J,B),mult(B,J))
                         for x,y in zip(a,b)), 'reflection')
            signs += 1
        print('den',den,'p',p,'digits',prec,'asc',got)
    print('MATCH',len(lines)-1,'ordinary',ordinary,'nonsplit',nonsplit,'odd-half-reflections',signs)

if __name__=='__main__':
    check()
