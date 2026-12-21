"""Check the gain from coupling the two matrices on the SAME labels."""
from bridge import rank
from quick import quick
from pivots import low, pivot, test
from twist import form, blocks, evaluate
from math import comb
from fractions import Fraction as Fr

def falling(x,k):
    a=Fr(1)
    for i in range(k):
        a=a*(x-i)/(i+1)
    return a

def H(y,x,p):
    # Equation (4) of the logarithmic kernel.
    n=p-1
    q=(x+y)/n
    if q.denominator!=1:return Fr(0)
    q=int(q)
    return Fr((-1)**q,q)*sum((-1)**u*comb(q,u)*falling(-x+p*u-1,q-1)
                              for u in range(q) if x>n*u)

def prove(p,d,k,expect):
    Q=low(p,[p//2+1]*d)
    g=len(Q);D=d-2
    R={}
    for t,v in enumerate(zip(*Q)):
        if not pivot(v,R,p):break
    else:raise ArithmeticError('full rank')
    M=[x[:k] for x in Q[:k]]
    T=[x[:t] for x in Q[k:]]
    test(rank(M,p)==k and rank(T,p)==g-k)
    F=form(M,p,1)[2]
    B=blocks(F,p,1)
    base=quick(p,d,Q)
    test(base[0]=='open')
    dat=(g,t,rank(Q,p),rank(T,p),tuple(len(z) for z in B),base[-1])
    print(p,d,k,dat,flush=True);test(dat==expect)
    if p==7:
        test(len(B)==1)
        return
    def parity(L):return set(L)=={tuple(range(i,k,2)) for i in (0,1)}
    test(parity(B))
    C=evaluate(p,k,4,[(2,d)])
    test(parity(blocks(C[-1],p,4)))
    test([[x%p for x in r] for r in C[0]]==M)
    i=8; row=[]
    for j in range(k):
        v=H(Fr(D-2*i,2),Fr(D-2*j,2),p)*p
        x=v.numerator*pow(v.denominator,-1,p)%p
        if x:row.append((j,x))
    print('row of pH',i,row)
    test(row==[(13,2),(33,4)])
    test(rank(T+[Q[j][:t] for j,x in row],p)==g-k+2)
    print('tail with rows 13 and 33',g-k+2,flush=True)

if __name__=='__main__':
    prove(5,103,41,(51,44,47,10,(20,21),4))
    prove(7,297,18,(148,138,142,130,(18,),4))
    prove(7,299,128,(149,132,140,21,(128,),16))
    print('PASS')
