// Exact integer recomputation of selected p == 1 mod 32 coefficients.
// Supply primes separated by spaces. No NTT, lifting, or eigenvalue bounds.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
using u32=uint32_t;
using u64=uint64_t;
using i64=int64_t;
static void check(bool b){if(!b)throw runtime_error("invalid prime or overflow");}
// Add both divisors from each pair once. Only odd arguments are required.
static vector<u32> sigma(u32 n){
    vector<u32> a(n/2+1);
    for(u32 d=1;d*d<=n;d+=2){
        a[d*d/2]+=d;
        for(u32 j=d+2;j<=n/d;j+=2)a[d*j/2]+=d+j;
    }
    return a;
}
static i64 evaluate(u64 p,const vector<u32>& a){
    i64 c=0;
    for(u64 x=1;x*x<=p;x+=2){
        if((p-x*x)%16)continue;
        u32 b=u32((p-x*x)/16);
        // (-1)^(j+m) = (-1)^b when m=b-j^2, so each row is unsigned.
        i64 row=0;
        for(u32 j=0;j*j<=b;j++){
            u32 m=b-j*j;
            i64 r=1;
            if(m){
                u32 odd=m;
                while(!(odd&1))odd>>=1;
                r=((m&1)?8ll:24ll)*a[odd/2];
            }
            row+=(j?2:1)*r;
        }
        if(b&1){
            check(c>=numeric_limits<i64>::min()+row);
            c-=row;
        }else{
            check(c<=numeric_limits<i64>::max()-row);
            c+=row;
        }
    }
    return c;
}
int main(int argc,char** argv){
    check(argc>1);
    u32 bound=0;
    vector<u64> primes;
    for(int i=1;i<argc;i++){
        u64 p=stoull(argv[i]);
        check(p>=3 && p<(1ull<<32) && p%32==1);
        for(u64 d=3;d*d<=p;d+=2)check(p%d!=0);
        primes.push_back(p);
        bound=max(bound,u32(p/16));
    }
    auto a=sigma(bound);
    for(u64 p:primes){
        i64 c=evaluate(p,a);
        check(c>=i64(2*p)-numeric_limits<i64>::max());
        i64 gap=i64(2*p)-c;
        cout<<"DIRECT,"<<p<<','<<c<<','<<gap<<',';
        if(gap){
            int v=0;
            for(i64 d=gap;d%2==0;d/=2)++v;
            cout<<v;
        }else cout<<"inf";
        cout<<endl;
    }
    cout<<"OK"<<endl;
}
