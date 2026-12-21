"""Five-adic Front A, independently with integer factorial quotients."""
from math import comb


def v(n):
    if n == 0:
        return None
    t = 0
    while n % 5 == 0:
        n //= 5
        t += 1
    return t


def orbit(k, mod):
    # A_2=bin(2k,k)/4^k, A_3=(3k)!/(k!^3 27^k)
    # A_4=(4k)!/((2k)! k!^2 64^k)
    a, b, c=comb(2*k,k), comb(3*k,k), comb(4*k,2*k)
    return (a*pow(4,-k,mod)%mod, a*b*pow(27,-k,mod)%mod, a*c*pow(64,-k,mod)%mod)


def sums(mults, exp=10):
    mod = 5**exp
    vals = {}
    total = 0
    for k in range(625):
        a, b, c=orbit(k,mod)
        x,y,z=mults
        total = (total + pow(a,x,mod)*pow(b,y,mod)*pow(c,z,mod))%mod
        if k+1 in (5,10,25,50,125,625):
            vals[k+1]=total
    return vals


def run():
    for mults,expected in [
        ((20,20,60),(4,5)),
        ((40,20,40),(4,5)),
        ((20,40,40),(3,4))]:
        F=sums(mults)
        D=F[25]-F[5]**2
        B=F[50]*F[5]-F[25]*F[10]
        C=F[125]*F[5]-F[25]**2
        E=F[625]*F[25]-F[125]**2
        if (v(D),v(B))!=expected: raise ArithmeticError(mults)
        print(mults,"D,B,C,E",v(D),v(B),v(C),v(E),"F(5),F(25),F(10),F(50) mod 5^6",*[F[i]%15625 for i in (5,25,10,50)])
    print("PASS")


if __name__=='__main__':run()
