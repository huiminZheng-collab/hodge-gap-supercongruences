"""Check Sun's original convolution against the triangular sum, independently.
All arithmetic is modulo a power of p. Neither operator nor power series interpolation is used.
"""
from math import comb

def table(p,n,mod):
    # G_n=sum 4^j C(2j,j) C(2n-2j,n-j)^2
    x=[comb(2*j,j) % mod for j in range(n)]
    a=[pow(4,j,mod)*t % mod for j,t in enumerate(x)]
    b=[t*t % mod for t in x]
    # a_n = (1/4)_n (3/4)_n / (2^n (n!)^2) = C(4n,2n) C(2n,n) / 128^n
    t=[comb(4*j,2*j)*v*pow(128,-j,mod)%mod for j,v in enumerate(x)]
    P=[0]
    for k in range(n):
        g=sum(a[j]*b[k-j] for j in range(k+1)) % mod
        orig=g*x[k]*pow(128,-k,mod)%mod
        tri=sum(t[j]*t[k-j] for j in range(k+1)) % mod
        if orig!=tri:
            raise ValueError((p,k,g,orig,tri))
        P.append((P[-1]+orig)%mod)
    return P

def order(t,p):
    if not t:
        return 99
    e=0
    while t%p==0:
        t//=p
        e+=1
    return e

def run():
    # Small balanced tests including p|m and primes for both classes mod 8.
    count=coeff=0
    for p,n in ((5,1250),(7,1029),(13,845),(23,1058)):
        J=16
        mod=p**J
        P=table(p,n,mod)
        coeff+=n
        for s in range(2,6):
            N=n//p**s
            if not N:break
            vals=[]
            for m in range(1,N+1):
                t=(P[m*p**s]-p*p*P[m*p**(s-2)])%mod
                v=min(J,order(t,p))
                if v<3*s-1:
                    raise ArithmeticError((p,s,m,t))
                count+=1
                vals.append(v)
            print('p',p,'s',s,'m=1..',len(vals),'min',min(vals),'m=1 residue', (P[p**s]-p*p*P[p**(s-2)])%mod,'mod',mod)
    print('OK',coeff,'term comparisons,',count,'congruences')
if __name__=='__main__':
    run()
