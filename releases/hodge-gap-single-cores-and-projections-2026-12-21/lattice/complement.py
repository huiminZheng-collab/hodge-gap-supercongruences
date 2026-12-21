"""Complement tests from uncompressed low rows, using no log-kernel coefficients."""
from pivots import low, test, pivot, orbits
from math import comb

def check(p,e,a,u):
    P=p**e; n=p-1; h=n//2; G=h*P; g=G+a
    r=[h+1]*(n*P-1)+[u+1, (p-u)%p]+[0,1]*a
    M=low(p,r)
    # Coprime rational pairs extracted independently when possible.
    for m in [3,4,6]:
        if m<p and min(orbits(p,[m]))==u+1:
            test(sorted(orbits(p,[m]))==sorted([u+1,(p-u)%p]))
    A={}
    for j,v in enumerate(zip(*M)):
        if j==g-h:break
        test(pivot(v,A,p),p,e,a,u,j)
    test(len(A)==g-h)
    w=(P-1)//2
    # Reconstruct complementary columns from the original V(b(T^P)),
    # using the same translation recurrence with nP central factors.
    L=low(p,[h+1]*(n*P)+[1]) # order 2G+1, the extra threshold zero
    for b in range(h):
        v=[0]*a+[v[P*b] for v in L]
        test(pivot(v,A,p),p,e,a,u,b)
        pos=[i for i,x in enumerate(v[a:]) if x]
        test(pos and all(i%n<h and i%p!=h for i in pos),p,e,a,u,b)
        # Remove the output unit, checking the P-spaced small degrees.
        raw=v[a:].copy()
        for i in range(G):
            raw[i]=(raw[i]-sum((-1)**k*comb(w,k)*raw[i-k*n] for k in range(1,i//n+1)))%p
        test(all(i%P==0 and i//P<=b for i,x in enumerate(raw) if x))
    test(len(A)==g)
    F=1 if a else pow(-1,u,p)*(h-u)*pow(h,-1,p)%p
    test(M[0][0]==F)
    piv={}
    for v in zip(*M):pivot(v,piv,p)
    corank=g-len(piv)
    test(corank==u)
    R={}
    for j,v in enumerate(zip(*M)):
        if not pivot(v,R,p):
            test(j==g-u);break
    else:test(u==0)
    if not a and not u:
        bare=low(p,[h+1]*(n*P-1))
        test([line[1:] for line in M[1:]]==bare and not any(M[0][1:]))
    return F,corank

if __name__=='__main__':
    total=0
    for p,e in ((3,1),(3,2),(3,3),(5,1),(5,2),(7,1),(7,2),(11,1),(13,1)):
        for a in (0,2):
            out=[check(p,e,a,u) for u in range(p//2+1)]
            print(p,e,a,out,flush=True)
            total+=len(out)
    print('PASS',total)
