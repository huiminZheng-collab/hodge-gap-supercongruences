"""Extend the first 44 survivors using all translates at 5 and 11."""
from check import get,compatible,survives,realize,require
from flint import nmod_poly as poly,nmod_mat
from collections import Counter
from math import gcd

def leading(p,n,x,y,z):
    # Use actual exponents on all translates and include the output unit.
    require(n<=p and z>=10)
    T=poly([0,1],p)
    R=T**n
    d=x+2*(y+z+1)
    unit=(1-T**(p-1)).pow_mod((-d*pow(2,-1,p))%p,R)
    H=[]
    for b in range(p):
        W=unit
        for m,k in ((2,x),(3,y),(4,z),(6,1)):
            B=T**0
            for i in range(1,m):
                if gcd(i,m)==1:
                    for j in range(1,(i*pow(m,-1,p)-1)%p+1):
                        B*=1+(T+b)*pow(j,-1,p)
            W=(W*B.pow_mod(k,R))%R
        H.append(W)
    cols=[sum((H[b]*(T+b)**j for b in range(p)),0*T) for j in range(n)]
    u,v=cols[:2]
    for size in range(2,n+1):
        D=nmod_mat([[int(col[i]) for col in cols[:size]] for i in range(size)],p)
        if not D.det(): continue
        if u[1]: return size,"first"
        if not u[0] and v[0]:return size,"zero"
        if len({int(v[t]/u[t]) for t in range(size) if u[t]})>1:return size,"ratio"
    return 0,"pass"

def main():
    A,B=get()
    strong5=[]
    for x in range(5):
        for s in range(20):
            z=(s-x)%20+20
            require((not leading(5,4,x,0,z)[0])==((x,s) in A))
            if not leading(5,5,x,0,z)[0]:
                strong5.append((x,s))
    print("five rows",strong5,flush=True)
    require(strong5==[(0,10),(3,10)])
    witness=Counter()
    joint=Counter()
    total=0
    survivors=0
    relevant=0
    for item in compatible(A,B):
        u,v,w=item
        s=(u+v+w)%10
        pair=next((a,b) for a,b in A if a==u%5 and b%10==s)
        if pair in strong5:relevant+=1
        total+=1
        if not survives(11,*item):continue
        x,y,z=realize(item,A,B)
        if z<10: z+=4620
        require(not leading(11,6,x,y,z)[0])
        require(not leading(5,4,x,y,z)[0])
        a=leading(5,5,x,y,z)
        b=leading(11,10,x,y,z)
        require((not a[0])==(pair in strong5))
        witness[pair,b]+=1
        joint[a,b]+=1
        if not a[0] and not b[0]:survivors+=1
    print("relevant after five rows",relevant,"of",total)
    print("old survivors by pair at 5 and first failure at 11")
    for key in sorted(witness):
        print(key,witness[key])
    print("old survivors by first failures at 5 and 11")
    for key in sorted(joint):
        print(key,joint[key])
    print("final survivors",survivors)
    require(total==133100 and relevant==53240 and sum(joint.values())==44 and not survivors)
    print("PASS")

if __name__=="__main__":main()
