"""Direct modular orbit products, including exact CRT compatibility."""
from flint import nmod_poly as poly,nmod_mat
from itertools import product
from math import gcd,comb
from collections import Counter
from functools import cache

def require(value,*where):
    if not value:raise ValueError(where)

@cache
def datum(p):
    n={5:4,7:6,11:6}[p]
    T=poly([0,1],p)
    blocks={}
    for m in (2,3,4,6):
        D=T**0
        for j in range(1,m):
            if gcd(m,j)!=1:continue
            a=(j*pow(m,-1,p)-1)%p
            for s in range(1,a+1):
                D*=1+T*pow(s,-1,p)
        blocks[m]=[D(T+b).truncate(n) for b in range(p)]
    keep=[b for b in range(p) if blocks[4][b][0]]
    require(keep=={5:[0,1],7:[0,1],11:[0,1,2]}[p])
    tab={}
    for m in (2,3,4):
        for b in keep:
            d=blocks[m][b]
            require(d[0])
            a=[T**0]
            for j in range(1,p*(p-1)+1):
                a.append((a[-1]*d).truncate(n))
            require(a[-1]==1)
            tab[m,b]=a
    if p==7:require(all(tab[3,b][7]==1 for b in keep))
    if p==5:
        require(all(tab[3,b][1]==tab[4,b][1] and tab[2,b][5]==tab[3,b][5] for b in keep))
    return n,T,keep,blocks[6],tab

def survives(p,x,y,z):
    n,T,keep,F,tab=datum(p)
    x,y,z=[v%(p*(p-1)) for v in (x,y,z)]
    d=[tab[2,b][x]*tab[3,b][y]*tab[4,b][z]*F[b] for b in keep]
    cols=[]
    for j in range(n):
        col=sum((d[b]*(T+b)**j for b in keep),T*0)
        cols.append([int(col[k]) for k in range(n)])
        if j<1:continue
        if nmod_mat([v[:j+1] for v in cols],p).det():
            u,v=cols[:2]
            if u[1] or (not u[0] and v[0]):return False
            pts={(v[t]*pow(u[t],-1,p))%p for t in range(j+1) if u[t]}
            if len(pts)>1:return False
    return True

def get():
    A=[(x,s) for x,s in product(range(5),range(20)) if survives(5,x,s-x,0)]
    B=[(x,y,z) for x,z,y in product(range(42),range(42),range(7)) if survives(7,x,y,z)]
    print("first",A,len(B),Counter((x%2,z%2) for x,y,z in B),flush=True)
    require(len(A)==5 and len(B)==114)
    return A,B

def samples(A,B,mode):
    tested=[]
    for x7,y7,z7 in (B[:15] if mode==4 else B):
        for x5,s in A:
            if (x7+y7+z7-s)%2:continue
            first=next(j for j in range(x7,x7+210,42) if j%5==x5)
            if first<6:first+=210
            for k in range(11 if mode==4 else 1):
                x=first+210*k
                for t in range(0,12,2):
                    y=y7+7*t
                    if mode==4 and y<6:y+=140
                    z=next(j for j in range(z7,z7+420,42) if not (x+y+j-s)%20)
                    if z<6:z+=420
                    tested.append((x,y,z))
    passed=[t for t in tested if survives(11,*t)]
    require(len(tested)=={3:1710,4:2574}[mode] and not passed)
    require(sum(y<6 for x,y,z in tested)=={3:240,4:0}[mode])
    require(len({(x%110,y%110,z%110) for x,y,z in tested})==len(tested))
    print("sample",mode,len(tested),"small y",sum(y<6 for x,y,z in tested),"unique mod110",len({(x%110,y%110,z%110) for x,y,z in tested}),"hits",len(passed),flush=True)
    return tested

def compatible(A,B):
    pairs={(x%2,z%2) for x,y,z in B}
    for x,y in product(range(110),repeat=2):
        for x5,s in A:
            if x%5!=x5: continue
            for z in range((s-x-y)%10,110,10):
                if (x%2,z%2) in pairs:
                    yield (x,y,z)

def realize(item,A,B):
    x11,y11,z11=item
    for x7,y7,z7 in B:
        if (x7-x11)%2 or (z7-z11)%2:continue
        x=next(t for t in range(x11,x11+2310,110) if t%42==x7)
        z=next(t for t in range(z11,z11+2310,110) if t%42==z7)
        if x<6:x+=2310
        if z<6:z+=2310
        for y in range(y11,y11+1540,110):
            if y%7==y7 and (x%5,(x+y+z)%20) in A:
                triple=x,y if y>=6 else y+1540,z
                require(all(survives(p,*triple) for p in (5,7,11)))
                return triple
    raise ValueError(item)

if __name__=="__main__":
    A,B=get()
    X=samples(A,B,3)
    Y=samples(A,B,4)
    print("sample intersection",len(set(X)&set(Y)),flush=True)
    require(len(set(X)&set(Y))==202)
    require(len({(x,s%10) for x,s in A})==5)
    require(len({(x%2,z%2) for x,y,z in B})==4)
    cnt=hits=0
    for item in compatible(A,B):
        cnt+=1
        if survives(11,*item):
            hits+=1
            witness=realize(item,A,B)
            if hits<=3:print("witness",item,witness,flush=True)
    print("CRT",cnt,hits)
    require((cnt,hits)==(133100,44))
    print("PASS")
