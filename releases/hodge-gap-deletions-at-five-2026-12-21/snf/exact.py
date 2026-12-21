from bounds import *
from fractions import Fraction

def tabulate(U):
    out=[]
    for m,a,phi in costs():
        if a>60:continue
        raw=sum(c*coeff(m,u) for c,u in zip(cofactor(U),U))
        d,r=divmod(raw,factor(U))
        require(d>0 and not r)
        out.append((d,a,m))
    return sorted(out,key=lambda q:Fraction(q[0],q[1]),reverse=True)


def enumerate_sum(tab,top,exponent):
    from bisect import bisect_left
    modulus=5**exponent
    nodes=0
    sets=[[(-(d*t//a),i,d,a,m)
           for i,(d,a,m) in enumerate(tab) if a<=t] for t in range(top+1)]
    first=[[0]*len(tab)]
    ends=[[r[0] for r in group] for group in sets]
    for group in sets[1:]:
        indices=[r[1] for r in group]
        first.append([bisect_left(indices,start) for start in range(len(tab))])
    found=[]
    stack=[]
    def rec(j,t,res):
        nonlocal nodes
        nodes+=1
        if t==0:
            if res%modulus==0:
                found.append(tuple(sorted(stack)))
            return
        target=(res-1)%modulus+1
        start=first[t][j]
        if start>=len(sets[t]) or ends[t][start]>-target:return
        for k in range(start,len(sets[t])):
            q,i,d,a,m=sets[t][k]
            if q>-target: break
            stack.append(m)
            rec(i,t-a,res-d)
            stack.pop()
    rec(0,top,0)
    return nodes,found

def check(low=36):
    total_checked=set()
    for U,L0 in TARGETS.items():
        tab=tabulate(U)
        total=0
        positives=[]
        for t in range(60,low-1,-1):
            nodes,ans=enumerate_sum(tab,t,t-L0)
            total+=nodes
            if ans:
                print("intermediate",U,t,len(ans),flush=True)
            for candidate in ans:
                require(sum(deletion(m) for m in candidate)==t)
                pair=tuple(sorted(Counter(candidate).items()))
                require(not any(test(B,pair,t) for B in CUT),pair,t)
                total_checked.add(candidate)
            positives.extend(ans)
        print("SUMMARY",U,total,len(positives),flush=True)
    print("distinct survivors before H16",len(total_checked),flush=True)
    print("no survivor on",low,60,flush=True)
    print("PASS")

if __name__=="__main__":
    check()
