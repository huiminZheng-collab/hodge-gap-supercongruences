// Exact 1 mod 32 sieve for the extremal coefficient c_p=2p.
// c++ -O3 -std=c++17 extend.cpp -o extend
// c++ -O3 -std=c++17 -DSECOND extend.cpp -o recheck
// ./extend 32  (or any exponent in [10,32], optional final "rows").
// Each convolution is evaluated at both signs of X^N=1.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
using namespace std;
using u32=uint32_t;
using u64=uint64_t;
using i64=int64_t;
#ifdef SECOND
constexpr u32 P=3489660929u,ROOT=3; // 13 * 2^28 + 1
#else
constexpr u32 P=3221225473u,ROOT=5; // 3 * 2^30 + 1
#endif
static void check(bool b,const char* s="check failed") { if(!b) throw runtime_error(s); }
static inline u32 mul(u32 x,u32 y){return u64(x)*y%P;}
static inline u32 add(u32 x,u32 y){u64 z=u64(x)+y;return u32(z>=P?z-P:z);}
static inline u32 sub(u32 x,u32 y){return x<y?P-(y-x):x-y;}
static u32 power(u32 x,u32 e){
    u32 y=1;
    for(;e;e>>=1,x=mul(x,x)) if(e&1)y=mul(y,x);
    return y;
}
static void verify_modulus(){
    for(u32 d=2;d*d<=P;++d)check(P%d!=0);
    check(power(ROOT,(P-1)/2)==P-1);
}
// Bit-reversed frequencies. In layer b each block t has factor
// product_{j: bit_j(t)=1} omega_{2^(j+2)}. The two tables encode
// disjoint groups of bits to keep the working set small.
static void ntt(vector<u32>& a,bool inv){
    const u32 N=a.size(), K=1u<<14;
    array<u32,K>lo{},hi{};
    lo[0]=hi[0]=1;
    u32 h=inv?power(ROOT,P-2):ROOT;
    for(u32 i=1,j=2;i<N/2;i<<=1,++j){
        u32 z=power(h,(P-1)>>j);
        auto& table=i<K?lo:hi;
        u32 k=i<K?i:i/K;
        for(u32 l=0;l<k;++l)table[k+l]=mul(table[l],z);
    }
    for(u32 b=inv?1:N/2;b && b<N;b=inv?2*b:b/2){
        for(u32 start=0,t=0;start<N;start+=2*b,++t){
            u32 w=mul(lo[t%K],hi[t/K]);
            u32* x=a.data()+start;
            u32* y=x+b;
            if(inv){
                for(u32 j=0;j<b;++j){
                    u32 u=x[j],v=y[j];
                    x[j]=add(u,v);y[j]=mul(w,sub(u,v));
                }
            }else{
                for(u32 j=0;j<b;++j){
                    u32 u=x[j],v=mul(w,y[j]);
                    x[j]=add(u,v);y[j]=sub(u,v);
                }
            }
        }
    }
    if(inv){
        u32 k=power(N,P-2);
        for(auto& x:a)x=mul(x,k);
    }
}

// p=32*k+1.  Mark every odd divisor d from its square onward.
struct Candidate {u32 k;u32 odd;u32 sum;};
static vector<Candidate> sieve(u32 N){
    vector<bool> bad(N);bad[0]=true;
    for(u64 d=3;d*d<32ull*N;d+=2){
        u64 j=d;
        while(d*j%32!=1)j+=2;
        for(u64 k=(d*j-1)/32;k<N;k+=d)bad[k]=true;
    }
    vector<Candidate> out;
    out.reserve(count(bad.begin(),bad.end(),false));
    for(u32 k=1;k<N;k++)if(!bad[k])out.push_back({k,0,0});
    return out;
}
// A[k]: signed count of x>0 odd, j integral with
// x^2+16*j^2=32*k+1+16*parity, weight (-1)^j.
static vector<u32> theta(u32 N,u32 parity){
    vector<u32> a(N);
    const u64 r=1+16*parity;
    for(u64 x=1;x*x<32ull*N;x+=2){
        if(x*x%16!=1)continue;
        u64 b=(x*x/16+parity)%2;
        u32 first=(x*x+16*b-r)/32;
        if(first>=N)continue;
        if(!b)a[first]=add(a[first],1);
        for(u32 i=1-b;;i++){
            u32 k=first+2*i*(i+b);
            if(k>=N)break;
            a[k]=b?sub(a[k],2):add(a[k],2);
        }
    }
    return a;
}
// B[k]=(-1)^m r_4(m) for m=2*k+parity; r_4(0)=1.
// Store first prime divisors (any prime divisor works), then sigma_1
// of odd arguments, and lastly the respective four-square coefficients.
static vector<u32> signed_four(u32 N,u32 parity){
    vector<u32> b(N);
    const u32 end=parity?2*N:N;
    for(u32 d=3;d*d<end;d+=2)if(!b[d/2])
        for(u32 x=d*d;x<end;x+=2*d)b[x/2]=d;
    b[0]=1;
    for(u32 x=3;x<end;x+=2){
        u32 d=b[x/2];
        if(!d){b[x/2]=x+1;continue;}
        u32 y=x/d;
        u64 s=u64(d+1)*b[y/2];
        if(y%d==0)s-=u64(d)*b[(y/d)/2];
        check(s<(1ull<<32),"sigma overflow");
        b[x/2]=u32(s);
    }
    if(parity){
        for(auto& x:b)x=sub(0,u32(u64(x)*8%P));
    }else{
        for(u32 m=N-1;m;m--){
            u32 odd=m;
            while(!(odd&1))odd>>=1;
            b[m]=u64(b[odd/2])*24%P;
        }
        b[0]=1;
    }
    return b;
}
// Compute the ordinary low product by averaging mod X^N-1 and X^N+1.
// An N-th power equal to -1 realizes the second product by conjugation.
static void accumulate(u32 N,u32 parity,bool neg,vector<Candidate>& c){
    auto a=theta(N,parity);
    if(!parity)for(auto& t:c){
        check(a[t.k]==2 || a[t.k]==P-2,"binary count");
        if(!neg)t.odd=u32(a[t.k]!=2);
        else check(t.odd==u32(a[t.k]!=2),"parity mismatch");
    }
    auto b=signed_four(N,parity);
    const u32 eta=neg?power(ROOT,(P-1)/(2*N)):1;
    check(power(eta,N)==(neg?P-1:1),"twist");
    if(neg){
        u32 w=1;
        for(u32 i=0;i<N;i++,w=mul(w,eta)){
            a[i]=mul(w,a[i]);b[i]=mul(w,b[i]);
        }
    }
    ntt(a,false);ntt(b,false);
    for(u32 i=0;i<N;i++)a[i]=mul(a[i],b[i]);
    ntt(a,true);
    if(neg){
        u32 w=1,z=power(eta,P-2);
        for(u32 i=0;i<N;i++,w=mul(w,z))a[i]=mul(w,a[i]);
    }
    for(auto& t:c)t.sum=add(t.sum,a[t.k-parity]);
}
struct Stats{
    u64 primes=0,hash=0,raw=0;
    u64 counts[36]={};
    u64 gap=~u64(0),prime=0;
    i64 coeff=0;
    void report(u32 e) const{
        cout<<"PREFIX,"<<e<<','<<primes<<','<<hash<<','<<raw<<'\n';
        cout<<"MIN,"<<e<<','<<prime<<','<<coeff<<','<<gap<<'\n';
        for(u32 i=1;i<=35;++i)cout<<"V,"<<e<<','<<i<<','<<counts[i]<<'\n';
        cout<<flush;
    }
};
// The no-equality test needs only the residue modulo P.  For exact
// statistics lift Delta=2p-c_p by the mod-32 theorem and Deligne's bound.
static void report(const vector<Candidate>& c,u32 e,bool rows){
    Stats s;
    u32 next=min(e,30u);
    for(auto t:c){
        u64 p=32ull*t.k+1;
        while(next<e && p>=(1ull<<next))s.report(next++);
        u32 r=mul(t.sum,(P+1)/2);
        u32 raw=sub(u32((2*p)%P),r);
        if(raw==0){
            ++s.raw;
            cout<<"RAW,"<<p<<endl;
        }
        u64 gap=raw+u64((12*t.odd+32-raw%32)%32)*P;
        check(gap<=4*p,"Deligne range");
        i64 cp=i64(2*p)-i64(gap);
        if(!gap || gap==4*p)cout<<"EQUALITY,"<<p<<','<<cp<<endl;
        check(gap!=0 && gap!=4*p,"extremal prime");
        ++s.primes;
        s.hash=(s.hash+p)*1000000007ull+u64(cp);
        if(gap<s.gap){s.gap=gap;s.prime=p;s.coeff=cp;}
        u32 v=0;
        for(u64 u=gap;!(u&1);u>>=1)++s.counts[++v];
        if(v>=18)cout<<"DEEP,"<<p<<','<<cp<<','<<gap<<','<<v<<'\n';
        if(rows)cout<<"ROW,"<<p<<','<<cp<<'\n';
    }
    while(next<=e)s.report(next++);
}
int main(int argc,char** argv){
    check(argc==2 || argc==3,"exponent [10,32] and optional rows");
    u32 e=stoul(argv[1]);
    check(10<=e && e<=32,"exponent");
    u32 N=1u<<(e-5);
    bool rows=(argc==3 && string(argv[2])=="rows");
    verify_modulus();
    check(P%32==1 && (P-1)%(2*N)==0,"modulus");
    auto c=sieve(N);
    cout<<"SCAN,"<<e<<','<<N<<','<<P<<','<<c.size()<<endl;
    for(u32 parity=0;parity<2;++parity)for(u32 neg=0;neg<2;++neg){
        accumulate(N,parity,neg,c);
        cout<<"PASS,"<<parity<<','<<neg<<endl;
    }
    report(c,e,rows);
    cout<<"OK"<<endl;
}
