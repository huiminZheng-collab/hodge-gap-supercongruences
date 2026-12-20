"""Independent checks for the finite binomial weights."""
from math import comb
from direct import verify

def weights(N):
    r=[1]
    for j in range(1,N):
        step=0
        if 2*j>N:
            step,rem=divmod((-1)**j * (2**(2*j-N-1))*N*comb(j-1,N-j),2*j-N)
            verify(not rem,(N,j))
        r.append(r[-1]+step)
    return r

def check():
    terms=0
    jumps=0
    for n in range(1,100,2):
        for k,r in enumerate(weights(n)):
            true=sum((-1)**j*2**(k-j)*comb(k,j) for j in range(min(k,n-1-k)+1))
            verify(true==r,('definition',n,k))
            terms+=1
    for p,sd in [(3,7),(5,5),(7,4),(11,3),(13,3),(17,2),(19,2),(23,2),(29,2),(31,2)]:
        for s in range(1,sd+1):
            N=p**s
            r=weights(N); t=weights(N//p)
            for k,z in enumerate(r):
                a,b=divmod(k,p)
                verify((z-t[a])%p**(s+int(2*b<p))==0,(p,s,k,z,t[a]))
                jumps+=1
    print('definition checks',terms,'weight comparisons',jumps)
if __name__=='__main__':check()
