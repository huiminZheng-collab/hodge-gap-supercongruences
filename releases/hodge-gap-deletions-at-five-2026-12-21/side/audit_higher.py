from math import comb

def ord5(n):
    v=0
    if not n:return 999
    while n%5==0:
        v+=1
        n//=5
    return v

def iterate(n,mod):
    v=[0]*3
    terms=[1]*3
    yield [1,1,1]
    for j in range(1,n):
        for i,(A,B) in enumerate(((2*j-1,2*j),((3*j-2)*(3*j-1),9*j*j),((4*j-3)*(4*j-1),16*j*j))):
            va,vb=ord5(A),ord5(B)
            v[i]+=va-vb
            if v[i]<0:raise ArithmeticError()
            terms[i]=(terms[i]*(A//5**va)*pow(B//5**vb,-1,mod))%mod
        yield [t*pow(5,e,mod)%mod for t,e in zip(terms,v)]

m=5**15
inputs=[(20,20,60),(40,20,40),(20,40,40)]
sums=[{} for _ in inputs]
current=[0]*3
M=5**6
for i,(a,b,c) in enumerate(iterate(M,m)):
    if i<100 and ((a-comb(2*i,i)*pow(4,-i,m))%m or (b-comb(2*i,i)*comb(3*i,i)*pow(27,-i,m))%m or (c-comb(2*i,i)*comb(4*i,2*i)*pow(64,-i,m))%m):
        raise ArithmeticError(i)
    for j,(x,y,z) in enumerate(inputs):
        current[j]=(current[j]+pow(a,x,m)*pow(b,y,m)*pow(c,z,m))%m
        if i+1 in (1,5,10,25,50,125,625,3125,M):
            sums[j][i+1]=current[j]
for ex,F in zip(inputs,sums):
    vals=[ord5((F[5**s]*F[5**(s-2)]-F[5**(s-1)]**2)%m) for s in range(2,7)]
    if vals!=([3,4,5,6,7] if ex==inputs[2] else [4,5,6,7,8]):
        raise ArithmeticError("higher check")
    if ord5(F[50]*F[5]-F[25]*F[10])!=vals[0]+1:
        raise ArithmeticError("second check")
    print(ex,vals, 'difference at 5', (F[5**5]*F[5**3]-F[5**4]**2)%5**8)
print("PASS")
