"""Fourth-degree check with at least one nonhalf orbit."""
if not __debug__:
    raise RuntimeError("Run without Python optimization or use replay.py")

from transfer_check import weights,iterate,shift,value,vp
from math import comb,factorial

def determinant(rows):
    if not rows:return 1
    return sum((-1)**j*a*determinant([r[:j]+r[j+1:] for r in rows[1:]])
               for j,a in enumerate(rows[0]))%5

def first(k,t):
    p=5
    D=5
    W=weights(p,D,[(2,k),(4,t)])
    U=[[0]*5 for _ in range(5)]
    for x,w in enumerate(W):
        for i,row in enumerate(shift(p,D,x)):
            for j,a in row:
                for ell in range(i,5):
                    U[ell][j]+=a*w[ell-i]
    return [[x//5**i%5 for x in row] for i,row in enumerate(U)]


def poly(vals,D):
    p=5
    data=vals[:]
    out=[0]*len(data);b=[1]
    M=5**D
    for j in range(len(data)):
        f=factorial(j)
        pv=p**vp(f,p)
        x=data[0]
        assert x%pv==0
        # assumes inputs known through D+vp(n!)
        c=x//pv*pow(f//pv,-1,M)%M
        for i,t in enumerate(b):
            out[i]=(out[i]+c*t)%M
        data=[y-x for x,y in zip(data,data[1:])]
        b=[v-j*u for u,v in zip(b+[0],[0]+b)]
    return out
def solve(polys,p=5,m=1,v=0):
    active=[]
    for a,D in polys:
        if not any(a):continue
        e=min([D]+[vp(x,p) for x in a if x])
        if e>=D:continue
        b=[x//p**e for x in a]
        active.append((b,D-e))
    if not active:
        yield (v,m)
        return
    for t in range(5):
        if any(value(a,t)%p for a,d in active):continue
        nexts=[]
        for a,d in active:
            b=[sum(a[j]*comb(j,i)*t**(j-i) for j in range(i,len(a)))*p**i%p**d for i in range(len(a))]
            nexts.append((b,d))
        yield from solve(nexts,p,m*p,v+m*t)
def system(k0,t,u,K,S):
    D=4*S-K
    n=(D-1)//2
    h=vp(factorial(n),5)
    tab=[]
    for j in range(n+1):
        k=k0+20*j
        W=weights(5,D+h,[(2,k),(3,u),(4,t-u)])[:3]
        tab.append(iterate(5,D+h,W,S))
    polys=[]
    for s in range(1,S+1):
        z=4*s-K
        for i in range(1,z):
            vals=[f[s-1][i] for f in tab]
            polys.append((poly(vals,z),z))
    return list(solve(polys))

def main():
    classes=[]
    removed_at_five=[]
    for t in range(1,25):
        for k in range(5,25):
            U=first(k,t)
            if not U[0][0] or U[1][0]:continue
            minors=[determinant([r[:n+1] for r in U[:n+1]]) for n in range(1,5)]
            if minors[-1]:continue
            if minors[-2]:
                assert U[2][0] or U[3][0]
                removed_at_five.append((k,t))
                continue
            K=1 if minors[1] else 3
            assert minors[1] or minors[0]
            classes.append((k,t,K))
    assert classes==[(22,1,3),(24,1,1),(18,2,1)]
    print("residual (k,t,K)",classes)
    print("further residuals excluded at gap five",removed_at_five)
    for k,t,K in classes:
        for u in range(t+1):
            res=[]
            for s in range(2,5):
                lifts=system(k,t,u,K,s)
                res.append(lifts)
                if not lifts:break
            print((k,u,t-u),res)
            assert not lifts
if __name__=="__main__":main()

def sixth():
    import itertools
    low=[]
    for t in range(1,25):
        for k in range(5,25):
            U=first(k,t)
            if U[0][0] and not any(U[i][0] for i in range(1,5)):
                assert k%5==0 and t%5==0
                low.append((k,t))
    print("possible first four vanishing",len(low))
    retained=[]
    for K,T,U in itertools.product(range(1,21),range(1,22),range(5)):
        k=5*K
        W=weights(5,7,[(2,k),(3,U),(4,5*T-U)])
        f=[sum(w[j] for w in W)//5**j for j in range(7)]
        if f[0]%5==0 or any(x%25 for x in f[1:4]):continue
        # In the first six rows, test D55 and the two kernel generators.
        def C(i,j):
            def coeff(i):
                total=0
                for x,w in enumerate(W):
                    for e in range(min(i,j)+1):
                        total+=w[i-e]*comb(j,e)*x**(j-e)*5**e
                return total//5**i
            return (coeff(i)-coeff(0)*f[i]*pow(f[0],-1,5))%5
        if C(5,5):continue
        assert f[5]%5==0
        for i in range(1,6):
            assert C(i,5)==0 and (C(i,6)-3*C(i,1))%5==0
        retained.append((K,T,U))
    assert retained==[(1,19,0),(6,14,0),(11,9,0),(16,4,0)]
    print("sixth residuals",retained)
if __name__=="__main__":sixth()
