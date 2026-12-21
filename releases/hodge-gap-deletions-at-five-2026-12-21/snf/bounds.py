"""All mixed, all single orbits, and edge certificates for the enlarged sieve."""
from mix import *
from collections import defaultdict

# Order is part of the first-match count.
TARGETS={
    (5,7,11,13):12,
    (3,5,7,9):18,
    (3,5,9,11):14,
    (3,7,9,11):11,
    (3,5,7,11):18
}

def first_disagreement(mask,H,u):
    delta=(mask^(mask>>u))&((1<<(H-u))-1)
    return (delta&-delta).bit_length()-1 if delta else INF

def coverage():
    n=Counter()
    for mask in range(1,1<<19,4):
        j={u:first_disagreement(mask,19,u) for u in range(3,14,2)}
        idx=next((U for U,L0 in TARGETS.items() if all(
            j[u]+cost(u)-v(c)<=L0 for u,c in zip(U,cofactor(U)))),None)
        n[idx]+=1
    require(n[None]==0 and sum(n.values())==2**17)
    return n

def factor(U):
    c=cofactor(U)
    g=gcd(*(sum(y*(t**u-t) for u,y in zip(U,c)) for t in range(U[-1]+1)))
    return g//5**v(g)

def general():
    n=coverage()
    require(len(costs())==1543)
    require(all(2*a+(m>6)<=phi and a==deletion(m) for m,a,phi in costs()))
    maxloss=[]
    for U,L0 in TARGETS.items():
        d=factor(U)
        A=knapsack(U)
        require(all(z%d==0 for z in A))
        levels=[t for t,x in enumerate(A) if t<=L0 or x>=d*5**(t-L0)]
        print("U",U,"c",cofactor(U),"divisor",d,"labels",n[U],"loss",L0,"last",max(levels))
        maxloss.append(max(levels))
    require(maxloss==[60,49,53,52,56])

def pure():
    # The graph search is auxiliary. Verify each binary word independently.
    require(len(CUT)==80)
    words=0
    for mask in range(1,1<<16,4):
        cap={u:cost(u)+first_disagreement(mask,16,u) for u in STEPS}
        cap[0]=1
        require(any(all(cap[u]<=w for u,w in B) for B in CUT))
        words+=1
    print("H16 masks",words,"cuts",len(CUT))
    h=Counter()
    top=[]
    tab=[(m,a,phi) for m,a,phi in costs() if a<=60]
    count=0
    for m,a,phi in tab:
        require(2*a+(m>6)<=phi and a==deletion(m))
        pair=((m,1),)
        threshold=score(pair)
        h[threshold]+=1
        for k in range(1,60//a+1):
            if k*a>=16:
                count+=1
                if k*a<=threshold+v(k) and any(test(B,pair,k*a,k) for B in CUT):
                    top.append((k*a,m,k))
    print("all single cores",len(tab),"tests",count,"scores",sorted(h.items()))
    print("a >= 16",top)
    require(top==[(16,23,4),(16,84,4),(16,88,2),(16,132,2),
                  (16,164,1),(16,176,1),(16,258,1),(16,294,1)])
    print("all 949 independently varied O6+O8")
    checks=0
    for a in range(25,51):
        for x in range(1,a):
            pair=((6,x),(8,a-x))
            require(not any(test(B,pair,a) for B in CUT),pair)
            checks+=1
    require(checks==949)
    print(0,"of",checks)

def effective():
    def pyrep(m):
        p=5**220
        x=(pow(M(m),4,p)-1)%p
        s,t=0,x
        for i in range(1,500):
            e=5**v(i)
            s=(s+(-1)**(i-1)*(t//e)*pow(i//e,-1,p))%p
            t=t*x%p
            if not t:
                break
        return s//5
    z={m:min(v(pyrep(m)-L(m)),220) for m in (2,3,4)+MS}
    print("original log agreement",z)
    require(min(z.values())==216 and z[2]==216)

if __name__=="__main__":
    effective()
    general()
    pure()
    print("PASS")
