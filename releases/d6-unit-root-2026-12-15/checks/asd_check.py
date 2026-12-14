"""Compute the three-term residual by p-unit tracking and certify the table."""
from math import comb


def require(test, msg):
    if not test:
        raise ArithmeticError(msg)


def eta_coefficients(n):
    # Direct expansion of q*E_1^8*E_4^4 + 8*q^2*E_4^12
    def term(start, coeff, powers):
        v = [0] * (n+1)
        v[start] = coeff
        for m,d in powers:
            for j in range(m,n+1,m):
                for _ in range(d):
                    for k in range(n,j-1,-1):
                        v[k] -= v[k-j]
        return v
    return [x+y for x,y in zip(term(1,1,[(1,8),(4,4)]),term(2,8,[(4,12)]))]


def split(n, p):
    if n <= 0:
        raise ArithmeticError("zero or negative input")
    v = 0
    while n % p == 0:
        v += 1
        n //= p
    return v,n


def values(p, indices, M):
    # The recurrent unit is retained even when the sixth power vanishes.
    ans = {}
    total, unit, v = 0,1,0
    for k in range(1,max(indices)+1):
        total = (total+pow(unit,6,M)*pow(p,6*v,M)) % M
        b,u = split(2*k-1,p)
        c,w = split(2*k,p)
        v += b-c
        unit = unit*u*pow(w,-1,M) % M
        if k in indices:
            ans[k] = total,v,unit
    return ans


def main():
    primes = (3,5,7,11,13,17,19,23,29,59,97,109)
    a = eta_coefficients(max(primes))
    table = {3:(20,11,1,0), 5:(-74,10,4,4), 7:(-24,11,3,4),
             59:(16876,12,55,47), 97:(48866,12,30,38)}
    rows = 0
    for p in primes:
        M = p**42
        inputs = sorted({1,2,4,5,p}) if p <= 11 else ([1,2] if p in table else [1])
        data = values(p,{N*j for j in (1,p,p*p) for N in inputs},M)
        for N in inputs:
            F,w,z = data[N]
            h,n = split(N,p)
            require(split(comb(2*N,N),p)[0] == w, (p,N,"valuation"))
            r = (data[p*p*N][0]-a[p]*data[p*N][0]+p**5*F) % M
            v,u = split(r,p)
            require(v >= 11-(p==5)+6*(w+h), (p,N,"bound"))
            if p in table and N <= 2:
                ap,ell,one,two = table[p]
                j = ell+6*(w+h)
                require(a[p]==ap and v>=j and j<42, (p,N,"precision"))
                val = (r//p**j)*pow(n*z,-6,p) % p
                require(val == (one,two)[N-1], (p,N,"table"))
            print("ASD",p,N,a[p],v,u%p,w,h,sep=",")
            rows += 1
    require(rows==29, "coverage")
    print("ASD_OK",rows,sep=",")


if __name__ == "__main__":
    main()
