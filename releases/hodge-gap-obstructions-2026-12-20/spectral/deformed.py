"""One resultant for the local obstruction, finite precision checks.
Run python -B deformed.py alongside spectral_check.py. Standard library only.
"""
from fractions import Fraction as Q
from itertools import permutations
from math import prod
from spectral_check import (char_poly, check, mat, norm, order,
                            polydiv, prepare, reduced, size, vp)


def resultant(a,b):
    # Sylvester determinant over Z. Lists in ascending powers.
    a,b = list(a),list(b)
    while b and not b[-1]:
        b.pop()
    if not b:
        return 0
    m,n = len(a)-1,len(b)-1
    rows = []
    for f,k in ((a,n),(b,m)):
        for i in range(k):
            rows.append([0]*i + list(reversed(f)) + [0]*(k-1-i))
    check(len(rows)<=8,"small determinant")
    return sum((-1)**sum(i<j and x>y for i,x in enumerate(s) for j,y in enumerate(s))
               *prod(rows[i][x] for i,x in enumerate(s))
               for s in permutations(range(m+n)))


def bounds(N,m,l):
    if m == 1:
        return N//l,N//l
    if l == 1:
        return N,N
    return max(0,(N-1)//(m*(l-1))), (N+1)*(m-1)//m


def deformed(label,U,p,r,P,expected):
    # Obtain B^circ and C^circ from the transfer matrix, including the
    # finite integrality check for C^circ. Normalized precision p^P.
    n = len(U)
    K = (n-P)//r
    check(K+1 >= r and (K+1)*(K+2)//2-r*(K+1) >= P, "tail")
    A,B = char_poly(U,p**n)
    _,C = reduced(A,p,n)
    b,m = min((vp(t,p)-r*i,i) for i,t in enumerate(B[:K+1]))
    l = -b
    check(m>0 and 0<l<P,(m,l))
    check(all(vp(c,p)+l>=r*i for i,c in enumerate(C[:K+1])), "C^circ not integral")
    modulus = p**P
    def scaled(F):
        return [u*p**l//p**(r*i) % modulus for i,u in enumerate(F[:K+1])]
    W = prepare(scaled(B),p,P,m)
    eta = polydiv(scaled(C),W,modulus)[1]
    q,a = order(eta,W,p,P,l)
    check(a is not None, "increase working precision")
    E = W[:]
    if l >= 2:
        E[0] = (E[0]+p) % modulus
    check(E[-1]==1 and vp(E[0],p)==1 and all(a%p==0 for a in E[:-1]),"Eisenstein")
    D = resultant(E,eta) % modulus
    old = resultant(W,eta) % modulus
    check(D==norm(eta,E,modulus) and old==norm(eta,W,modulus), "resultant sign")
    N = min(m*vp(c,p)+i for i,c in enumerate(eta))
    check(N<P and vp(D,p)==N,"norm precision")
    lower,upper = bounds(N,m,l)
    check(lower<=q<=upper,(lower,q,upper))
    check((q,r*q-l+a)==expected,(q,l,a))
    print(label,"p",p,"r",r,"m",m,"l",l,"j inf")
    print("  precision",P,"W",W,"E",E,"eta",eta)
    print("  old resultant mod p^P",old,"new",D,"v(new)",N,"ord_t",q,
          "bounds",lower,upper,"first loss valuation",r*q-l+a)
    return (m,l,N,q,old)


def main():
    P = 14
    n = size(3,P)
    p = 5
    U = [[0]*n for _ in range(n)]
    U[0][:2] = [1,1]
    U[1][:2] = [p**2,p**2]
    U[2][2] = p**2
    U[3][3] = p**3
    check(deformed("repeated + boundary",U,p,3,P,(1,2)) == (2,2,3,1,0),
          "repeated-root case")
    # Exact lift W=(t-p)^2, eta=(1-p)(p^2-pt) in the repeated-root case.
    W = [p*p,-2*p,1]
    eta = [(1-p)*p*p,(p-1)*p]
    check(resultant(W,eta)==0 and resultant([p*p+p,-2*p,1],eta)==p**3*(p-1)**2,
          "exact synthetic resultant")
    print("  exact synthetic resultants 0",p**3*(p-1)**2)
    a,b,c = (Q(1,2),), (Q(1,3),Q(2,3)), (Q(1,4),Q(3,4))
    for label,p,r,alpha,tau,expected in [
        ("mixed k=4",5,3,a*4+b,1,(1,2)),
        ("two thirds pairs and one fourths pair",19,2,b*2+c,-1,(2,3))]:
        U = mat(alpha,tau,p,size(r,P))
        deformed(label,U,p,r,P,expected)
    print("All checks passed.")


if __name__ == "__main__":
    main()
