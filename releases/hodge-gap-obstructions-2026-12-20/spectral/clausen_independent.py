"""Independent challenge of the Clausen triangular formula.
Uses the symmetric square differential recurrence, not the digit operator.
Only necessary cross-products are checked in the moving case.
"""
from fractions import Fraction as Q


def check(ok, tag):
    if not ok:
        raise ArithmeticError(tag)


def vp(s,p):
    if not s:
        return float("inf")
    n = 0
    while s%p == 0:
        n += 1
        s //= p
    return n


def rotate(u,p):
    i = -u.numerator * pow(u.denominator,-1,p) % p
    return (u+i)/p, min(i,p-1-i)


def sums(u,p,N,precision,states=False):
    a,b = u.numerator,u.denominator
    v,w = a*(b-a), b*b
    # nu = v/w
    u0,u1 = 0,1
    out = [0,1]
    loss = 0
    k = N-1
    while k:
        k //= p
        loss += 3*k
    M = p**precision
    inv = pow(w,-1,M)
    weighted = [0,-v*inv % M]
    mod = M*p**loss
    for n in range(1,N):
        c = (2*(2*n-1)*(w*n*(n-1)+2*v)*u1 -
             (n-1)*(w*n*(n-2)+4*v)*u0) % mod
        d = 4*w*n**3
        pw = p**(3*vp(n,p))
        mod //= pw
        check(c%pw == 0, ("division",p,u,n))
        u0,u1 = u1, c//pw*pow(d//pw,-1,mod) % mod
        out.append((out[-1]+u1)%M)
        weighted.append((weighted[-1]+(n*(n-1)//2-v*inv)*u1)%M)
    check(mod == M, "precision loss")
    # Exact convolution check on its first six terms.
    terms = [Q(1)]
    for i in range(min(6,N)-1):
        terms.append(terms[-1]*(u+i)*(1-u+i)/(2*(i+1)**2))
    for i in range(len(terms)):
        y = sum(terms[j]*terms[i-j] for j in range(i+1))
        check((out[i+1]-out[i]-y.numerator*pow(y.denominator,-1,M))%M==0,
              (p,u,i))
    return (out,weighted) if states else out


def audit(u,p,depth=3):
    digits = []
    z = u
    while not digits or z != u:
        z,d = rotate(z,p)
        digits.append(d)
    v,h = rotate(u,p)
    r = 1
    if h % 2:
        v,k = rotate(v,p)
        if k % 2 == 0:
            return []
        r = 2
    E = 3*depth+3
    M = p**E
    A,B = sums(u,p,2*p**depth,E), sums(v,p,2*p**(depth-r),E)
    tests = [(s,m,A[m*p**s],B[m*p**(s-r)]) for s in range(r,depth+1) for m in (1,2)]
    deficits = []
    for s,m,x,y in tests:
        for t,k,z,w in tests:
            if (s,m) >= (t,k):
                continue
            n = min(E,vp((x*w-y*z)%M,p))
            check(n>=3*s+1-r,(p,u,r,s,m,t,k,n))
            deficits.append(n-(3*s+1-r))
        if r == 2 and rotate(u,p)[0] in (u,1-u):
            n = min(E,vp((x-p*p*y)%M,p))
            check(n>=3*s-1,("stationary",p,u,r,s,m,n))
            deficits.append(n-(3*s-1))
    print("p",p,"u",str(u),"h orbit",digits,"r",r,"checks",len(deficits),
          "min excess",min(deficits))
    return deficits


def main():
    tests = []
    for p in (5,7,11):
        H = (p-1)//2
        us = [Q(1,2),Q(1,4)]
        for ds in [(0,p-1),(0,H,1),(1,1,H),(H,H,0),(H,H,H,1),(0,0,H),(1,H,H)]:
            us.append(Q(sum(d*p**i for i,d in enumerate(ds)),p**len(ds)-1))
        for u in us:
            tests.extend(audit(u,p,4 if p <= 5 else 3))
    print("Passed",len(tests),"checks,",tests.count(0),"sharp.")


if __name__ == "__main__":
    main()
