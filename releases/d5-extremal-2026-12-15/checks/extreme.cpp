// C++17. Exact prime-index search for the two real eta coefficients.
// Build: g++ -O3 -std=c++17 extreme.cpp -o extreme
// Run:   ./extreme 1 30       or   ./extreme 5 29
// The optional third argument "rows" also prints every prime coefficient.
// Defining SECOND selects a different NTT modulus for an independent lift.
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
constexpr u32 P=2281701377,ROOT=3;  // 17 * 2^27 + 1
#else
constexpr u32 P=2013265921,ROOT=31; // 15 * 2^27 + 1
#endif
static void check(bool b) { if(!b) throw runtime_error("check failed"); }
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
// Packed sigma_1(2i+1). The same storage is used for small prime
// factors, then sigma values, then the four-square or triangular series.
static vector<u32> fourth(u32 L,bool fifth){
    vector<u32> b(2*L);
    const u32 end=fifth?2*L:L;
    for(u32 d=3;d*d<end;d+=2)if(!b[d/2])
        for(u32 x=d*d;x<end;x+=2*d)b[x/2]=d;
    b[0]=1;
    for(u32 x=3;x<end;x+=2){
        u32 d=b[x/2];
        if(!d){b[x/2]=x+1;continue;}
        u32 y=x/d;
        u64 s=u64(d+1)*b[y/2];
        if(y%d==0)s-=u64(d)*b[(y/d)/2];
        check(s<(1ull<<32));
        b[x/2]=u32(s);
    }
    if(fifth){
        for(u32 i=0;i<L;++i)b[i]=u64(b[i])*4%P;
    }else{
        for(u32 m=L-1;m;m--){
            u32 odd=m;
            while(!(odd&1))odd>>=1;
            u32 v=u64(b[odd/2])*((m&1)?8:24)%P;
            b[m]=(m&1)?sub(0,v):v;
        }
        b[0]=1;
    }
    return b;
}
// [Q^n] psi(Q) phi_4(Q^2), where n=g*i+parity.
static vector<u32> binary_theta(u32 L,u32 g,u32 parity,vector<uint16_t>& y){
    vector<u32> a(2*L);
    for(u32 t=0;t*(t+1)/2<g*L;++t){
        u32 n=t*(t+1)/2;
        if(n%g!=parity)continue;
        a[n/g]=add(a[n/g],1);
        for(u32 j=1;n+2*j*j<g*L;++j){
            u32 index=(n+2*j*j)/g;
            if(!y.empty())y[index]=uint16_t(j);
            auto& v=a[index];
            v=(j&1)?sub(v,2):add(v,2);
        }
    }
    return a;
}
// All primes of the form stride*i+r, 0<=i<L. Mark by every odd
// divisor from its square on. This is independent of the eta sieve.
static vector<bool> composite(u32 L,u32 stride,u32 r){
    vector<bool> a(L);
    if(r==1)a[0]=true;
    for(u32 d=3;d*d<stride*L;d+=2){
        u32 j=d;
        while(d*j%stride!=r)j+=2;
        for(u32 k=d*j/stride;k<L;k+=d)a[k]=true;
    }
    return a;
}
// Deligne and the mod 4 congruence select the unique lift mod 4P.
static i64 lift(u32 r,u32 p,bool fifth){
    i64 v=r;
    while((v&3)!=(fifth?0:2))v+=P;
    if(v>2ll*P)v-=4ll*P;
    check(-2ll*p<=v && v<=2ll*p);
    return v;
}
struct Item {u32 p=0;i64 c=0;u32 gap=0;};
static ostream& operator<<(ostream& o,const Item& x){
    return o<<x.p<<','<<x.c<<','<<x.gap;
}
struct Stats{
    u64 count=0,hash=0;
    array<Item,32> first{};
    array<u64,32> n{};
    array<Item,16> mixed{};
    array<u64,16> q{};
    static constexpr u32 primes[16]={3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59};
    Item pos,neg,rpos,rneg;
    vector<Item> small;
    static void update(Item x,Item& best,Item& relative){
        if(!best.p || x.gap<best.gap || (x.gap==best.gap && x.p<best.p))best=x;
        if(!relative.p || u64(x.gap)*relative.p<u64(relative.gap)*x.p)relative=x;
    }
    void feed(u32 p,i64 c){
        ++count;hash=(hash+p)*1000000007ull+u64(c);
        Item x{p,c,u32(2ll*p-c)},y{p,c,u32(2ll*p+c)};
        if(!x.gap || !y.gap){cout<<"EQUALITY,"<<x<<endl;return;}
        update(x,pos,rpos);update(y,neg,rneg);
        if(x.gap<=256)small.push_back(x);
        for(u32 k=1;k<32 && !(x.gap&((1u<<k)-1));++k){
            ++n[k];if(!first[k].p || first[k].p>p)first[k]=x;
        }
        if(x.gap%32==0){
            u32 d=x.gap/32;
            for(u32 i=0;i<16 && d%primes[i]==0;++i){
                d/=primes[i];++q[i];
                if(!mixed[i].p || mixed[i].p>p)mixed[i]=x;
            }
        }
    }
    void report(string tag){
        cout<<"GROUP,"<<tag<<','<<count<<','<<hash<<'\n';
        if(!count)return;
        cout<<"POS,"<<pos<<"\nNEG,"<<neg<<"\nRPOS,"<<rpos<<"\nRNEG,"<<rneg<<'\n';
        for(u32 k=1;k<32 && (k<=21 || n[k]);++k)
            cout<<"POW2,"<<k<<','<<n[k]<<','<<first[k]<<'\n';
        u64 m=32;
        for(u32 i=0;i<16 && q[i];++i){
            m*=primes[i];cout<<"MIXED,"<<m<<','<<q[i]<<','<<mixed[i]<<'\n';
        }
        sort(small.begin(),small.end(),[](Item a,Item b){return a.p<b.p;});
        for(auto x:small)cout<<"SMALL,"<<x<<'\n';
    }
};
// Empirical implications only. The scan counts violations explicitly.
struct Tests{
    static constexpr u32 levels[4]={7,9,10,12};
    array<u64,4> tested{},failed{},necessary{};
    array<u64,2> converse{};
    void feed(u32 p,i64 c,u32 y){
        u32 gap=u32(2ll*p-c);
        bool ok[4];
        ok[0]=(p%16==1 && y%4==0);
        ok[1]=(p%16==1 && y%8==0);
        ok[2]=(p%32==1 && y%8==0);
        ok[3]=(ok[2] && y/8%2==(p-1)/32%2);
        for(u32 i=0;i<4;++i){
            if(ok[i])++necessary[i];
            if(!(gap% (1u<<levels[i]))){
                ++tested[i];
                if(!ok[i]){
                    if(failed[i]==0)cout<<"FIRST_FAIL,"<<levels[i]<<','<<p<<','<<c<<','<<y<<endl;
                    ++failed[i];
                }
            }
        }
        if(gap%128==64 && ok[0])++converse[0];
        if(gap%512==256 && ok[1])++converse[1];
    }
    void report(){
        for(u32 i=0;i<4;++i)
            cout<<"TEST,"<<levels[i]<<','<<tested[i]<<','<<failed[i]<<','<<necessary[i]<<'\n';
        cout<<"EXACT6_Y4,"<<converse[0]<<"\nEXACT8_Y8,"<<converse[1]<<'\n';
    }
};
int main(int argc,char** argv){
    if(argc<3 || argc>4)throw runtime_error("need residue 1 or 5, exponent, optional rows");
    u32 r=stoul(argv[1]),e=stoul(argv[2]);
    bool fifth=r==5;
    check((fifth || r==1) && e>=8 && e<=(fifth?29u:30u));
    bool rows=argc==4 && string(argv[3])=="rows";
    verify_modulus();
    u32 g=fifth?1:2,L=(1u<<e)/(8*g);
    cout<<"SCAN,"<<r<<','<<(1u<<e)<<','<<2*L<<','<<P<<endl;
    Stats all,filtered;Tests tests;
    auto b=fourth(L,fifth);
    ntt(b,false);
    for(u32 parity=0;parity<g;++parity){
        u32 start=r+8*parity;
        vector<uint16_t> y(fifth?0:L);
        auto a=binary_theta(L,g,parity,y);
        auto bad=composite(L,8*g,start);
        if(!fifth)for(u32 i=0;i<L;++i)if(!bad[i]){
            check(y[i] && a[i]==(y[i]%2?P-2:2));
        }
        ntt(a,false);
        for(u32 i=0;i<2*L;++i)a[i]=mul(a[i],b[i]);
        ntt(a,true);
        check(a.back()==0);
        u64 n0=all.count;
        for(u32 i=0;i<L;++i)if(!bad[i]){
            u32 p=8*g*i+start;
            i64 c=lift(a[i],p,fifth);
            if(!fifth){
                u64 expected=(parity?13:1)*(1+u64(p%32)*(p%32))+20*(y[i]%2);
                check((u64(c)&31)==(expected&31));
                if(!parity && !(y[i]%2))filtered.feed(p,c);
                tests.feed(p,c,y[i]);
            }else{
                check((u64(c)&7)==4);
            }
            all.feed(p,c);
            if(rows)cout<<"ROW,"<<p<<','<<c<<','<<(fifth?0:y[i])<<'\n';
        }
        cout<<"CLASS,"<<8*g<<','<<start<<','<<all.count-n0<<endl;
    }
    all.report("ALL");
    if(!fifth){filtered.report("FILTERED");tests.report();}
    cout<<"OK"<<endl;
}
