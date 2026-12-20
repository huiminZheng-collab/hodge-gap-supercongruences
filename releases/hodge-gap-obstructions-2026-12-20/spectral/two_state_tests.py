"""Two-state Clausen sums. Independent of transfer weights.
Checks cross-products eliminating c and exact stationary c^2=p^2 cases.
Run python -B two_state_tests.py in this directory.
"""
from fractions import Fraction as Q
from clausen_independent import sums, rotate, vp, check


def run(p, digits, depth):
    u = Q(sum(d*p**i for i,d in enumerate(digits)),p**len(digits)-1)
    v,h = rotate(u,p)
    w = u
    state = 0
    for r in range(1,len(digits)+2):
        w,h0 = rotate(w,p)
        state = (state + h0)%2
        if state == 0:
            break
    check(state == 0, ("period",u,p,digits))
    E, maxm = 3*depth+4, 2
    M = p**E
    A = sums(u,p,maxm*p**depth,E,True)
    B = sums(v,p,maxm*p**(depth-1),E,True)
    count = []
    for i in range(2):
        j = (i+h)%2
        tests = [(s,m,A[i][m*p**s],B[j][m*p**(s-1)]) for s in range(1,depth+1)
                 for m in range(1,maxm+1)]
        for s,m,x,y in tests:
            for t,n,z,w0 in tests:
                if (s,m)>=(t,n):
                    continue
                # y,w0 integral. A common multiplier would force these.
                q = min(E,vp((x*w0-y*z)%M,p))
                check(q>=3*s,(p,u,digits,"one-step",i,s,m,t,n,q))
                count.append(q-3*s)
    cross = []
    if 2<=r<=depth:
        C = sums(w,p,maxm*p**(depth-r),E)
        tests = [(s,m,A[0][m*p**s],C[m*p**(s-r)]) for s in range(r,depth+1)
                 for m in range(1,maxm+1)]
        for s,m,x,y in tests:
            for t,n,z,w0 in tests:
                if (s,m)>=(t,n):
                    continue
                q = min(E,vp((x*w0-y*z)%M,p))
                check(q>=3*s+1-r,(p,u,digits,"return",r,s,m,t,n,q))
                cross.append(q-(3*s+1-r))
            if r==2 and v in (u,1-u):
                q = min(E,vp((x-p*p*y)%M,p))
                check(q>=3*s-1,(p,u,digits,"exact",r,s,m,q))
                cross.append(q-(3*s-1))
    print("p",p,"digits",digits,"u",str(u),"first return",r,"state checks",len(count),
          "sharp",count.count(0),"return checks",len(cross),"sharp",cross.count(0))
    return count,cross,r


def main():
    checks,returns = [],[]
    for p,depth in [(5,4),(7,3),(11,3)]:
        H = (p-1)//2
        ds = dict.fromkeys([
            (H,), (0,p-1), (1,), (1,0), (1,2), (1,0,0), (1,2,0), (1,0,1,H),
            (1,2,1,H), (1,H,H), (H,H,0), (0,H,1), (H,0,H,1),
            (H,2,H,H), (1,0,2,1), (1,2,2,1), (p-2,p-3,p-2), (2,1,1)
        ])
        for digs in ds:
            z,c,r = run(p,digs,depth)
            checks.extend(z)
            returns.extend(c)
    print("All passed: per-step cross-products",len(checks),"sharp",checks.count(0),
          "return tests",len(returns),"sharp",returns.count(0))


if __name__ == "__main__":
    main()
