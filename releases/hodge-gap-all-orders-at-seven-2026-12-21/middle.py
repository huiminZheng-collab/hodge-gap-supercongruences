"""Prime seven, 3--5 deletions, simultaneous inverse moments."""
from functools import cache
from math import gcd, prod
from collections import Counter
p=7
M=p**3

def catalog(a):
    ans=[]
    for m in range(8,7**(a+1)+1):
        if m%7==0:continue
        j,c=1,0
        while 7*j<m and c<=a:
            c+=gcd(j,m)==1
            j+=1
        if c<=a: ans.append((c,m))
    return sorted(ans)

def lists(a,types,start=0):
    if not a:
        yield ()
        return
    for i in range(start,len(types)):
        c,m=types[i]
        if c>a:break
        for t in lists(a-c,types,i):
            yield (m,)+t

def mobius_terms(m):
    ls=[(m,1)]
    d=2
    while d*d<=m:
        if not m%d:
            ls.extend([(v//d,-s) for v,s in ls])
            while not m%d:m//=d
        d+=1
    if m>1:ls.extend([(v//m,-s) for v,s in ls])
    return ls

@cache
def data(m):
    P=[1]
    e=[0]*5
    q=1
    for i in range(1,m):
        if gcd(i,m)>1:continue
        x=i*pow(m,-1,p*M)%(p*M)
        if x%7==1:continue
        if x%7:
            ys=[x]
        else:
            ys=[1-x,1+x]
            P=[(u+x//7*v)%M for u,v in zip([0]+P,P+[0])]
        for y in ys:
            q=q*y%M
            for j in range(1,6):
                e[j-1]+=pow(y,-j,M)-1
    D=mobius_terms(m)
    c=sum(s*d*((pow(d,6*M,7*M*M)-1)//(7*M)) for d,s in D)
    L=sum(s*(d**3-d) for d,s in D)
    return P,tuple(x%M for x in e+[c,L]),q

def polynomial(row):
    f=[1]
    for m in row:
        P=data(m)[0]
        g=[0]*(len(P)+len(f)-1)
        for i,x in enumerate(P):
            for j,y in enumerate(f):g[i+j]+=x*y
        f=[v%M for v in g]
    return f

F=[data(m)[1] for m in range(2,7)]

def gauss():
    A=[[*r[:3],(r[3]-r[1]-r[2])//7,(r[4]-r[2])//7]+[int(j==i) for j in range(5)] for i,r in enumerate(zip(*F)) if i<5]
    for r in list(zip(*F)):
        assert (r[3]-r[1]-r[2])%7==(r[4]-r[2])%7==0
    print('transformed',[[x%7 for x in r[:5]] for r in A])
    for j in range(5):
        k=next(k for k in range(j,5) if A[k][j]%7)
        A[k],A[j]=A[j],A[k]
        B=[x*pow(A[j][j],-1,M)%M for x in A[j]]
        for i in range(5):
            if i!=j:A[i]=[(v-A[i][j]*x)%M for x,v in zip(B,A[i])]
        A[j]=B
    return [r[5:] for r in A]

def solve(row,inv):
    z=list(map(sum,zip(*(data(m)[1] for m in row))))
    y=[-sum(u*v for u,v in zip(r,z))%M for r in inv]
    assert not (y[3]%7 or y[4]%7)
    v,w=y[3]//7,y[4]//7
    x=[y[0],(y[1]-v)%M,(y[2]-v-w)%M,v,w]
    for j in range(7):z[j]=(z[j]+sum(n*f[j] for n,f in zip(x,F)))%M
    assert not any(z[:5])
    return x,z[-2],z[-1]

def run(a,types,inv):
    cnt=Counter()
    out=[]
    for row in lists(a,types):
        cnt['start']+=1
        z=polynomial(row)
        assert len(z)==a+1
        if any(z[i]%7 for i in range(2,a,2)):continue
        cnt['even']+=1
        if any((z[i]+(-7*a+49*z[a-1])*z[i-1]+49*(a*(a+1)//2)*z[i-2])%7**min(3,a-i+1) for i in range(2,a,2)):continue
        cnt['jet']+=1
        x,c,l=solve(row,inv)
        if (c+7**(a-1)*z[1])%343:continue
        cnt['linear']+=1
        if a>3 and (2*l-7**(a-3)*z[3])%7**min(3,a-2):continue
        cnt['cubic']+=1
        q=prod(data(m)[2] for m in row)*prod(pow(data(m)[2],n,M) for m,n in enumerate(x,2))%M
        P=(1-pow(q,1-M,M))%M
        assert P%49==0
        out.append((row,x,P//49))
    print(a,dict(cnt),'last',len(out))
    if len(out)<14:print(out)
    return out

if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    t=catalog(5)
    print(Counter(c for c,m in t))
    inv=gauss()
    for a in range(3,6):run(a,t,inv)
