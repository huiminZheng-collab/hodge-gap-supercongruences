from audit import *
from collections import deque

def cuts(S,H):
    start=tuple([INF]*len(S))
    seen=set()
    def dfs(B):
        if B in seen:
            return
        seen.add(B)
        if any(all(u>=v for u,v in zip(k,B)) for k in known):
            return
        # Interleave positive and negative moves
        q=deque([0]); back={0:None}
        while q and 1 not in back:
            x=q.popleft()
            for i,s in enumerate(S):
                for y in (x+s,x-s):
                    if 0<=y<H and y not in back and (t:=cost(s)+min(x,y))<B[i]:
                        back[y]=(x,i,t)
                        q.append(y)
        if 1 not in back:
            known[:]=[k for k in known if not all(u<=v for u,v in zip(k,B))]
            known.append(B)
            return
        bound={}
        x=1
        while x!=0:
            x,i,t=back[x]
            bound[i]=max(bound.get(i,0),t)
        for i,t in sorted(bound.items(),key=lambda x:-x[1]):
            dfs(B[:i]+(t,)+B[i+1:])
    known=[]
    dfs(start)
    return [((0,1),)+tuple((s,u) for s,u in zip(S,k) if u<INF) for k in known]
STEPS=tuple(range(3,16,2))
CUT=cuts(STEPS,16)

@cache
def omega(B):
    tau=base(B)[0][3]
    return tuple((rows,fee-tau) for rows,fee in base(B)[1] if len(rows)==4)

def score(pair):
    return max(min(fee+rowaug(rows,pair) for rows,fee in omega(B)) for B in CUT)

def list_weights(cap=25000):
    a=[(m-1)//5 for m in range(cap+1)]
    phi=list(range(cap+1))
    for m in range(1,cap+1):
        for k in range(2*m,cap+1,m):
            a[k]-=a[m]
            phi[k]-=phi[m]
    return [(m,a[m],phi[m]) for m in range(6,cap+1) if m%5 and a[m]<=208]

def universal():
    tab=list_weights()
    print('width',len(CUT),'combinations',sum(len(omega(B)) for B in CUT))
    print('denominators',len(tab),tab[-1])
    records=[]
    h=Counter()
    for m,a,phi in tab:
        require(2*a<int(phi)+int(m==6) and a==deletion(m))
        pair=((m,1),)
        threshold=score(pair)
        h[threshold]+=1
        for k in range(1,208//a+1):
            if k*a>=15 and k*a<=threshold+v(k):
                if any(test(B,pair,k*a,k) for B in CUT):
                    records.append((k*a,m,k))
        if m%200==99: print(m,len(records),h,flush=True)
    print('thresholds',h)
    print('top',len(records),sorted(records,reverse=True)[:55])
