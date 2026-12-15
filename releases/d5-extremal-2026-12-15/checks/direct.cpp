// C++17. Selected prime coefficients over the integers.
// No modular transform, congruence, or bound for eigenvalues is used.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <utility>
#include <vector>
using namespace std;
using i64=int64_t;
using u32=uint32_t;
static const pair<u32,i64> landmarks[]={
    {5,4},{13,20},{17,-10},{97,150},{113,-190},{1201,2210},
    {25793,1410},{248033,164290},{339617,580930},
    {19902913,-27434110},{28049969,-25581662},{68146657,-54023230},
    {119077661,238154980},{153087521,-306160350},
    {327893873,655772130},{330913021,-661800300},
    {528288193,-202763390},{836541001,-1673076898}
};
static void check(bool b){if(!b)throw runtime_error("check failed");}
int main(){
    u32 bound=0;
    for(auto [p,c]:landmarks){
        check(p%4==1 && p<(1u<<(p%8==1?30:29)));
        for(u32 d=2;d*d<=p;++d)check(p%d!=0);
        bound=max(bound,p/(p%8==1?16u:4u));
    }
    // Sum by opposite divisors on odd integers, independently of the
    // prime-factor recursion used in extreme.cpp.
    vector<u32> sigma(bound/2+1);
    for(u32 d=1;d*d<=bound;d+=2){
        sigma[d*d/2]+=d;
        for(u32 j=d+2;j<=bound/d;j+=2)sigma[d*j/2]+=d+j;
    }
    for(auto [p,expected]:landmarks){
        i64 c=0;
        for(u32 x=1;x*x<=p;x+=2){
            if(p%8==1 && (p-x*x)%16!=0)continue;
            for(u32 j=0;x*x+16*j*j<=p;++j){
                u32 r=p-x*x-16*j*j;
                i64 w=(j==0?1:(j%2?-2:2));
                if(p%8==1){
                    if(!r){c+=w;continue;}
                    u32 m=r/16,odd=m;
                    while(odd%2==0)odd/=2;
                    c+=w*(m%2?-8:24)*sigma[odd/2];
                }else{
                    check(r%8==4);
                    c+=w*4*sigma[(r/4)/2];
                }
            }
        }
        check(c==expected);
        cout<<"DIRECT,"<<p<<','<<c<<','<<2ll*p-c<<','<<2ll*p+c<<'\n';
    }
    cout<<"DIRECT_OK,"<<(sizeof(landmarks)/sizeof(landmarks[0]))<<'\n';
}
