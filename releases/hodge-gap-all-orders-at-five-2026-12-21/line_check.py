"""Check the stable image obstruction at 5. Run with assertions enabled."""
if not __debug__:
    raise RuntimeError("Run without Python optimization or use replay.py")

from five_empty import square

def mm(M,N):
    return [[sum(x*y for x,y in zip(row,col))%5 for col in zip(*N)] for row in M]

def check(k,u,v):
    q,r,m=square(k,u,v)
    _,A,B,C=[x%5 for x in m[1]]
    _,D,E,F=[x%5 for x in m[2]]
    _,G,H,I=[x%5 for x in m[3]]
    assert A==0
    x=m[1][1]//5%5
    if u+v==1:
        assert D==0
        M=[[x,B,C],[m[2][1]//5%5,E,F],[G,0,0]]
        assert M==[[2,2,2],[0,0,0],[0,0,0]] and (q,r)==(2,0)
    else:
        assert B==0
        M=[[x,m[1][2]//5%5,C],[D,E,0],[G,H,0]]
        assert M==[[[4,1,3,0][u],0,1],[2,0,0],[0,0,0]] and q==1
    N=mm(mm(M,M),M)
    if x==0:
        assert N==[[0]*3 for _ in range(3)] and u==3
        label='nilpotent'
    else:
        assert N[0][0] and all((N[0][0]*N[i][j]-N[i][0]*N[0][j])%5==0
                                for i in range(3) for j in range(3))
        assert mm(M,N)[0][0] and q
        label='dim M=1, b_A=b_W=1'
    print(k,u,v,M,label)

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    for u in range(2):check(23,u,1-u)
    for u in range(4):check(1,u,3-u)
