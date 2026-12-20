"""Check the reduced recurrence on direct full sums, using the pure plus polynomial.
Python 3.10+, standard library. Run alongside twisted.py and check_half.py.
"""
from twisted import check, vp
from check_half import pure

def kappa(p,d):
    e=d//2
    S=[j for j in range(0,d-1,2) if j!=e-1]
    if p>d:
        return d+len(S)*(d-1)//2
    t=e+1
    u=d
    while t>=p:
        u-=1
        t//=p
    return u+sum(min(j,u) for j in S)

def va(m,p,d):
    return d*sum(vp(2*k-1,p)-vp(k,p) for k in range(1,m+1))

def sums(indices,p,d,prec):
    mod=p**prec
    unit=1
    order=0
    total=0
    table={}
    for k in range(1,max(indices)+1):
        if order<prec:
            total=(total+pow(unit,d,mod)*p**order)%mod
        if k in indices:
            table[k]=total
        x,y=2*k-1,2*k
        i,j=vp(x,p),vp(y,p)
        order+=d*(i-j)
        unit=unit*(x//p**i)*pow(y//p**j,-1,mod)%mod
        check(order>=0,'valuation')
    return table

def run(d,p):
    _,(P,_)=pure(d,p)
    h=len(P)-1
    k=kappa(p,d)
    base=[m for m in range(1,2*p+1) if m*p**h<=100000]
    if not base:
        return 0,0
    prec=max(k+va(m,p,d)+d*vp(m,p) for m in base)+6
    table=sums({m*p**i for m in base for i in range(h+1)},p,d,prec)
    ordinary=table[p]%p!=0
    excess=[]
    for m in base:
        a=k+va(m,p,d)+d*vp(m,p)
        val=vp(sum(t*table[m*p**(h-i)] for i,t in enumerate(P))%p**prec,p)
        check(val>=a,(d,p,m,a,val))
        excess.append(min(val-a,6))
    print('d',d,'p',p,'degree',h,'kappa',k,'ordinary',int(ordinary),
          'mmax',base[-1],'excess capped at 6',*excess)
    return len(base),excess.count(0)

if __name__=='__main__':
    count=sharp=0
    for d,last in [(4,23),(6,23),(8,13),(10,13),(12,5),(14,5),(16,3)]:
        for p in [3,5,7,11,13,17,19,23]:
            if p<=last:
                a,b=run(d,p)
                count+=a
                sharp+=b
    print('recurrences',count,'sharp',sharp)
