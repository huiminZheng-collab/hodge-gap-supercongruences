"""Edge cases with 1 <= x <= 4 in the pure 234 family."""
from math import comb
from shadow import matrix,cutoff,det,demand,conv


def series(v,p,n):
    # (1-X^4)^v, with an integral lift reducing v modulo p^a > n.
    q=p
    while q<=n:q*=p
    return [(-1)**(i//4)*comb(v%q,i//4)%p if i%4==0 else 0 for i in range(n)]


def moments(x,w,n):
    H,_=matrix(5,x,0,w,n)
    v=-(x+2*w)*pow(2,-1,5**8)
    u=series(v,5,n)
    A=conv([r[0] for r in H],u,5,n)
    B=conv([r[1] for r in H],u,5,n)
    lam=B[0]*pow(A[0],-1,5)%5
    C=[(b-lam*a)%5 for a,b in zip(A,B)]
    return H,A,C


def shifted(x,s,n):
    def mul(*polys):
        out=[1]+[0]*(n-1)
        for f in polys:out=conv(out,f+[0]*(n-len(f)),5,n)
        return out
    # b(-X), b(X), or the extra pair in the proof.
    if x==s:
        a=mul(*([[1,2,2]]*x))
        b=mul(*([[1,3,2]]*x))
    else:
        a=mul([1,3],[1,3],[1,0,-1])
        b=mul([3,3],[1,3],[1,2],[1,2])
    rows=[[0]*n for _ in range(n)]
    for j in range(n):
        for i in range(n):
            rows[i][j]=((a[i-j] if i>=j else 0)+sum(b[i-t]*comb(j,t) for t in range(min(i,j)+1)))%5
    return rows


def main():
    for x in range(1,5):
        rem=[]
        for w in range(1,24):
            if x+2*w>=5 and not cutoff(5,x,0,w,4):rem.append(w)
        demand(rem=={1:[3,19],2:[17,18,19],3:[1,17],4:[1,16]}[x])
        print('small p=5',x,rem)
        for w in rem:
            if w>=4:continue
            for y in range(w+1):
                p=next(p for p in (7,11,13) if cutoff(p,x,y,w-y,4))
                print('small x y z p',x,y,w-y,p)
    for w in range(17,100,20):
        H,A,C=moments(2,w,10)
        k,i,z=next((k,i,det([r[:k] for r in H[:k]],5))
                   for k in range(2,11) for i in range(1,k)
                   if A[i]*C[i] and det([r[:k] for r in H[:k]],5))
        print('x=2 w k i det',w,k,i,z)
    for x,s,j in [(1,1,2),(2,1,1),(2,2,0),(3,3,0),(4,4,1)]:
        for Q in (5,25,125):
            k=Q+j+1
            d=det(shifted(x,s,k),5)
            demand(d)
            print('x s Q k det',x,s,Q,k,d)
            for U in (4,8,12,16):
                H,A,C=moments(x,Q*U-s,k)
                demand(A[-1] and C[-1] and det(H,5)==d)
    print("PASS")


if __name__=='__main__':main()
