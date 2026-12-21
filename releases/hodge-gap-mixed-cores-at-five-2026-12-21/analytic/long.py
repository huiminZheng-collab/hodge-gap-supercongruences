"""Cross-check the two long-pattern rows with a different traversal and coefficients."""
from collections import defaultdict
from functools import cache
from math import comb, prod
from exceptions import D, det, val, check

N=36
P=5**N

@cache
def proper(m):
    return [j for j in range(1,m) if m%j==0]

@cache
def mult(m):
    q,r=divmod(m**m,prod(mult(i) for i in proper(m)))
    check(not r)
    return q

@cache
def moment(m,u):
    return m**u-sum(moment(i,u) for i in proper(m))

@cache
def positive(m):
    return comb(m+4,9)-sum(positive(i) for i in proper(m))

@cache
def logarithm(m):
    X=(mult(m)**4-1)//5
    check(5*X+1==mult(m)**4)
    X %= P
    return sum((-1)**(i+1)*pow(X,i,P)*5**(i-1-val(i))*pow(i//5**val(i),-1,P)
               for i in range(1,2*N+1))%P

@cache
def delta(m,k):
    return det([[logarithm(j) if not u else moment(j,u)-moment(j,1)
                 for j in (m,2,3,4)] for u in (0,3,5,k)])


def run():
    # Order by decreasing denominator. The pruning bound is the largest
    # ratio still available, multiplied by the remaining weight.
    items=[(m,sum(D[m]),positive(m),delta(m,7)%P) for m in sorted(D,reverse=True)]
    check(len(items)==255 and all(x>0 for m,t,x,y in items))
    choices={}
    for t in range(7,36):
        limits={}
        hi=0
        for m,a,x,y in reversed(items):
            if a<=t:
                hi=max(hi,x*t//a)
                limits[m]=hi
        choices[t]=[(m,a,x,y,limits[m]) for m,a,x,y in items if a<=t]
    # Lookup weighted sums for unordered tails of total weight <= 6.
    groups=[[] for _ in range(7)]
    def append(path,t,x,y):
        groups[t].append((path[0] if path else 0,x,y,path))
        for m,a,z,w in items:
            if (not path or m<=path[-1]) and t+a<=6:
                append(path+(m,),t+a,x+z,y+w)
    append((),0,0,0)
    counts=[]
    last=[]
    for a in range(16,36):
        r=5**(a-10)
        s=5**(a-6)
        look=defaultdict(list)
        for t,g in enumerate(groups):
            for m,x,y,path in g:
                look[t,x%r].append((m,y,path))
        def search(t,top,x,y,path):
            if t<=6:
                n=0
                for m,w,suffix in look.get((t,(-x)%r),()):
                    if m<=top:
                        n+=1
                        if (y+w)%s==0:
                            last.append(tuple(reversed(path+suffix)))
                return n
            total=0
            needed=r-x%r
            for m,c,z,w,limit in choices[t]:
                if limit<needed:
                    break
                if m<=top:
                    total+=search(t-c,m,x+z,y+w,path+(m,))
            return total
        n=search(a,3600,0,0,())
        counts.append(n)
        print(a,n,len(last),flush=True)
    check(counts==[10632,4354,1748,703,275,89,36,9,4]+[0]*11, counts)
    check(last==[(6,9,22,24,38,63)])
    core=last[0]
    p=[1]
    for m in core:
        for c,n in enumerate(D[m]):
            for _ in range(n):
                p=[(c*i+j)%5 for i,j in zip(p+[0],[0]+p)]
    check(p==[0,0,0,3,3,2,1,4,0,1,3,3,1,2,1,0,1])
    check(val(sum(delta(m,11) for m in core))==4)
    print("Both rows and the last obstruction verified.")


if __name__=="__main__":
    run()
