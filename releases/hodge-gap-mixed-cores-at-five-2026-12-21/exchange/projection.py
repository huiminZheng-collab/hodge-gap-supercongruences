"""Common-label graph, affine centers, and primitive directions, including nonzero right sides."""
from exchange import CORE, need, moment, val, deletion_poly, cost, solve, directions, dot
from itertools import combinations, product
from collections import Counter

EX1=(7,12,18,18,18,18,18,42,42,42)
EX2=(6,6,7,7,7,8,9,18,18,33)

def data(C,beta):
    Q=deletion_poly(C)
    a=len(Q)-1
    h=max([0]+[i for i in range(2,a) if Q[i]])
    need(Q[2]==0 and all(i%2==h%2 for i in range(2,a) if Q[i]))
    delta=(h+1)%2
    rows={}
    # Edge tuple (i,j,form,required precision). None is forced equality.
    edges=[(i,1-delta,None,0) for i in range(2,h+1)]
    def add(u,j,k,target):
        key=u,target
        t=lambda m:moment(m,u,a+8)
        rows[key]=(tuple(t(m) for m in (2,3,4)),target-sum(t(m) for m in C))
        edges.append((j,j+u,key,k))
    add(1,0,a,beta*Q[1]%5*5**(a-1))
    for u in range(3,a,2):
        pure=lambda i:i//5**val(i)
        inv_rho=pure(u)*pure(u-1)%5 if u%4==1 else (-u//5**val(u))*3%5
        for i in range(u,a):
            j=i-u
            if Q[i] and j!=delta:continue  # endpoints already required equal
            k=a+1-cost(u)-j
            need(k>0)
            add(u,j,k,(-inv_rho*beta*Q[i])%5*5**(k-1))
    for i in range(3):
        rows['xyz'[i]]=(tuple(int(i==j) for j in range(3)),0)
    return a,rows,edges

def threshold(a,rows,edges,x,d=None):
    # Maximum bottleneck for the graph requiring x and x+5^s*d to
    # use the SAME word. Preexisting conflicts have permanent cost a.
    E=[]
    for i,j,key,k in edges:
        if key is None:w=a
        else:
            r,t=rows[key]
            if (dot(r,x)-t)%5**k:w=a
            elif d is None:continue
            else:w=k-val(dot(r,d))
        if w>0:E.append((w,i,j))
    p=list(range(a))
    def find(i):
        while p[i]!=i:i=p[i]
        return i
    for w,i,j in sorted(E,reverse=True):
        p[find(i)]=find(j)
        if find(0)==find(1):return w
    return 0

def analyze(C,beta,verbose=False):
    a,rows,edges=data(C,beta)
    M=5**a
    centers=[];spans=[]
    cnt=Counter()
    for I in combinations(rows,3):
        cnt['tried']+=1
        A,b=map(list,zip(*(rows[i] for i in I)))
        x=solve(A,b,5,M)
        if x is None or threshold(a,rows,edges,x):continue
        centers.append(x)
        cnt['kept']+=1
        exponents=[]
        for u in directions(A,5):
            s=threshold(a,rows,edges,x,u)
            v=tuple(y*5**s%M for y in u)
            need(threshold(a,rows,edges,tuple(t+z for t,z in zip(x,v)))==0)
            spans.append(v);exponents.append(s)
        if verbose:print('basis',I,'direction exponents',exponents)
    if not centers:return dict(cnt),None
    base=centers[0]
    spans += [tuple(y-z for y,z in zip(x,base)) for x in centers[1:]]
    out=[]
    for l in ((1,0,0),(0,1,0),(0,0,1),(0,1,1)):
        h=min([a]+[val(dot(l,y)) for y in spans])
        out.append((h,dot(l,base)%5**h))
    return dict(cnt),out

def main():
    cnt,t=analyze(CORE,1,True)
    print('20',cnt,t)
    need(t==[(17,80815975730),(16,120261582363),(16,107112954868),(18,990313990356)])
    for C in (EX1,EX2):
        print('13',C,'Q',deletion_poly(C))
        for b in (1,2,3,4):
            print('beta',b,*analyze(C,b))

if __name__=='__main__':main()
