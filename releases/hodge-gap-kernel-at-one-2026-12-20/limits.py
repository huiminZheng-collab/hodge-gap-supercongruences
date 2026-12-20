"""Local check for 7 <= p < d <= 31. Integer arithmetic."""
from math import gcd, comb
from struct import iter_unpack
from functools import lru_cache
from collections import Counter

def need(t,*why):
    if not t:raise ArithmeticError(why)

def lists(p):
    t=[[] for _ in range(32)]
    t[0].append(())
    for m in range(2,p):
        n=sum(gcd(i,m)==1 for i in range(1,m))
        for d in range(n,32):
            t[d].extend(a+(m,) for a in t[d-n])
    return t

def params(a,p):
    return [j*pow(m,-1,p)%p for m in a for j in range(1,m) if gcd(j,m)==1]

@lru_cache(None)
def jet(m,p):
    S=params([m],p)
    v=[]
    for b in range(p):
        t,u,w=1,0,0
        for a in S:
            for j in range(1,(a-1)%p+1):
                c=pow(j,-1,p)
                y=(1+b*c)%p
                t,u,w=t*y%p,(t*c+u*y)%p,(u*c+w*y)%p
        v.append((t,u,w))
    return tuple(v)
@lru_cache(15000)
def jets(a,p):
    if len(a)==1:return jet(a[0],p)
    return tuple((x*v%p,(x*w+y*v)%p,(x*t+y*w+z*v)%p)
                  for (x,y,z),(v,w,t) in zip(jets(a[:-1],p),jet(a[-1],p)))

def columns(v,p):
    ans=[]
    for j in range(3):
        ans.append(tuple(sum(x)%p for x in zip(*v)))
        if j<2:v=[(b*x,b*y+x,b*z+y) for b,(x,y,z) in enumerate(v)]
    return ans


@lru_cache(None)
def orbit_poly(m,p):
    F=[1]
    for v in params([m],p):
        for j in range(1,(v-1)%p+1):
            u=pow(j,-1,p)
            F=[(x+u*y)%p for x,y in zip(F+[0],[0]+F)]
    return int.from_bytes(b''.join(t.to_bytes(4,'little') for t in F),'little')

def unpack(y,p):
    data=y.to_bytes(4*((y.bit_length()+31)//32),'little')
    return [x[0]%p for x in iter_unpack('<I',data)]

@lru_cache(12000)
def poly(a,p):
    if len(a)==1:return orbit_poly(a[0],p)
    x=poly(a[:-1],p)*orbit_poly(a[-1],p)
    return int.from_bytes(b''.join(t.to_bytes(4,'little') for t in unpack(x,p)),'little')

@lru_cache(None)
def row_data(d,p,i,j):
    return [(k,comb(k+j,i)%p) for k in range(i+p-1-j,d*(p-1)//2+1,p-1) if k>=0 and comb(k+j,i)%p]

def check_low(a,p,d):
    F=unpack(poly(a,p),p)
    need(len(F)==1+d*(p-1)//2)
    def col(j):
        return tuple(-sum(F[k]*u for k,u in row_data(d,p,i,j))%p for i in range(g))
    g=(d-1)//2
    y=col(0)
    # Restore the unit series before using the first positive row of B1.
    # For the rank test multiplication by this series is invertible.
    n=p-1
    need((g-1)//n<p)
    def entry(i):
        s=0
        c=1
        for j in range(i//n+1):
            s+=c*y[i-n*j]
            c=c*(d+2*j)*pow(2*j+2,-1,p)%p
        return s%p
    t=next((i for i in range(1,g-1) if entry(i)),g-2)
    return not kernel(t+1,zip(y,*(col(j) for j in range(1,t+1))),p)

def test(a,p,d):
    v=jets(a,p)
    x,y,z=(sum(t)%p for t in zip(*v))
    if not x:return 0
    if d==p+1:
        if y or z:return 1
        b=min((-u)%p for u in params(a,p))
        if all(v[j][0]==(-1)**j*comb(b,j)*comb(b+j,j)%p for j in range(b+1)):return 2
        U=low_rows(params(a,p),p)
        if any(U[0][1:]):return 3
        return 9
    if y:
        v1=sum(b*t for b,(t,u,w) in enumerate(v))
        u1=sum(t+b*u for b,(t,u,w) in enumerate(v))
        if (x*u1-y*v1)%p:return 4
        if (x*sum(u+b*w for b,(t,u,w) in enumerate(v))-z*v1)%p:return 4
    elif z:
        (_,_,_),(f,g,h),(i,j,k)=columns(v,p)
        if (x*(g*k-j*h)+z*(j*f-g*i))%p:return 5
    if check_low(a,p,d):return 6
    U=low_rows(params(a,p),p)
    need([tuple(U[k][:3]) for k in range(3)]==columns(v,p))
    g=(d-1)//2
    t=next((i for i in range(1,g-1) if U[0][i]),g-2)
    need(kernel(t+1,zip(*(U[l] for l in range(t+1))),p))
    if not first_system(d,p,U):return 7
    return 9
if __name__=='__main__':
    import sys
    from pathlib import Path
    sys.path.insert(0,str(Path(__file__).resolve().parent))
    from bands import low_rows,kernel,first_system
    total=Counter()
    for p in (7,11,13,17,19,23,29):
        pool=lists(p)
        counts=Counter()
        for d in [p+1]+list(range(p+5,32)):
            for a in pool[d]:
                s=test(a,p,d);counts[s]+=1
                if s==9:print('candidate',p,d,a,flush=True)
        total.update(counts)
        print('prime',p,sorted(counts.items()),sum(counts.values()),flush=True)
        jets.cache_clear()
    print('all',sorted(total.items()),sum(total.values()))
    need(total[9]==0)
