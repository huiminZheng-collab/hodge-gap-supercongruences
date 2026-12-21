from band import *
def quick(p,d,Q):
    g=len(Q)
    cols=list(zip(*Q));A={};bad=set()
    for j,u in enumerate(cols):
        if not pivot(u,A,p):bad.add(j)
        elif not bad:prefix=A.copy()
    if not bad:return 'square',g,0,0
    t=min(bad);rho=len(bad)
    if not t:prefix={}
    J=[j for j in range(g) if j not in prefix]
    # columns of projection along A: complement indexed by J
    V=[[0]*len(J) for i in range(g)]
    for k,j in enumerate(J):V[j][k]=1
    for i,v in reversed(list(prefix.items())):
        V[i]=[(-sum(v[a]*V[a][j] for a in range(g) if v[a]))%p for j in range(len(J))]
    test(all(not any(sum(v[i]*V[i][j] for i in range(g))%p for j in range(len(J))) for v in cols[:t]))
    H={};eta=1 if d%2 else -1
    pairs=[(i,j) for i,a in enumerate(J) for j,b in enumerate(J) if i<=j and allowed(p,d,a,b,bad)]
    if not pairs:return 'small',t,rho,0
    def kill(x,y):
        if any(x) and any(y):pivot([(x[i]*y[j]+(eta*x[j]*y[i] if i!=j else 0))%p for i,j in pairs],H,p)
    for i in range(g):
        if not any(V[i]):continue
        for j in range(i,g):
            if not allowed(p,d,i,j,bad):kill(V[i],V[j])
            if len(H)==len(pairs):return 'prefix',t,rho,0
    tails=[[sum(v[i]*V[i][j] for i in range(g))%p for j in range(len(J))] for k,v in enumerate(cols) if k>=t and k not in bad]
    for i,x in enumerate(tails):
        for y in tails[i:]:kill(x,y)
    return ('isotropy' if len(H)==len(pairs) else 'open'),t,rho,len(pairs)-len(H)
if __name__=='__main__':
    for p in (5,7,11,13):
        for e in ([1,2,3] if p==5 else [1,2] if p==7 else [1]):
            for c in (1,2,3,4,5):
                d=(p-1)*p**e+c
                Q=low(p,[p//2+1]*d)
                r=quick(p,d,Q)
                if len(Q)<80:
                    a=testrows(p,d,Q)
                    test((r[1],r[2],r[-1])==(a[1],a[2],a[-1]))
                print(p,e,c,len(Q),Q[0][0],*r,flush=True)
    print('PASS')
