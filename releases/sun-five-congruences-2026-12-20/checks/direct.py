"""Direct recurrence checks. Python >= 3.9, no third-party modules."""
from math import comb

def verify(test, data):
    if not test:
        raise ArithmeticError(data)

def ord_cap(x,p,cap):
    v=0
    while v<cap and x%p==0:
        v+=1
        x//=p
    return v

def run(p,S):
    digits=max(10,3*S+1)
    mod=p**digits
    base=(128,256)
    pairs=[(72,576,-8),(48,-192,4)]
    if p!=7:pairs.append((63,-4032,64))
    pairs=[(x,y,c) for x,y,c in pairs if (x*y)%p]
    bases=base+tuple(v for x,y,c in pairs for v in (x,y))
    inv=[pow(v,-1,mod) for v in bases]
    w=[1]*len(inv)
    sums=[0]*len(inv)
    prev,G,C,A=0,1,1,1
    data=[]
    last_B,last_D=1,0
    target=p
    for n in range(p**S):
        if n<=28:
            verify(G==sum(4**j*comb(2*j,j)*comb(2*n-2*j,n-j)**2 for j in range(n+1)),('G',n))
            verify(C==comb(2*n,n) and A==C*C*comb(4*n,2*n),('A',n))
        h=(G%mod)*(C%mod)%mod
        terms=(h,A%mod)+(n*h,)*(len(bases)-2)
        for i,t in enumerate(terms):
            sums[i]=(sums[i]+w[i]*t)%mod
            w[i]=w[i]*inv[i]%mod
        if n+1==target:
            u,v=sums[:2]
            d=(u-v)%mod
            if not data:
                b=v%p
                delta=d//(p**3)%p
            s=len(data)+1
            verify((d-p**3*delta*pow(b,s-1,p))%p**4==0,('center',p,s,u,v))
            verify(v%p==pow(b,s,p),('Lucas',p,s,v))
            if s>=2:
                verify((d-B1*last_D)%p**5==0,('order five',p,s))
            else:
                B1=v
            if b and s>=2:
                verify((d*last_B-v*last_D)%p**(s+3)==0,('ordinary',p,s))
            if not b:
                verify(d%p**(3+2*(s//2))==0,('inert',p,s))
                if s==2: lam=v//p**2%p
                if s>=3 and s%2:
                    verify((d//p**(s+2)-delta*pow(lam,s//2,p))%p==0,('odd lead',p,s))
            last_B,last_D=v,d
            for j,(x,y,c) in enumerate(pairs):
                left,right=sums[2+2*j:4+2*j]
                verify((left-c*right)%p**2==0,('pair',p,s,x,y))
            data.append((ord_cap(d,p,digits),d//p**(3 if b else 3+2*(s//2))%p))
            target*=p
        prev,G=G,((32*n*(n+1)+12)*G-256*n*n*prev)//(n+1)**2
        C=C*(4*n+2)//(n+1)
        A=A*(4*n+1)*(4*n+2)*(4*n+3)*4//(n+1)**3
    verify(bool(b)==(p%8 in (1,3)),('unit',p,b))
    print('p',p,'b',b,'delta',delta,'(valuation, scaled residue)',data,flush=True)
    return S,S*len(pairs)

if __name__=='__main__':
    counts=[run(p,s) for p,s in [(3,8),(5,6),(7,4),(11,3),(13,3),(17,3),(19,3),(23,3),(29,2),(31,2),(37,2),(41,2),(43,2),(47,2)]]
    print('center checks',sum(x for x,y in counts),'weighted pairs',sum(y for x,y in counts))
