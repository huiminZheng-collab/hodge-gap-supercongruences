// Exact residue join and the two-digit even-coefficient test at p=7.
// Build with g++ -std=c++17 -O3 seven_sieve.cpp -o seven_sieve
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <string>
#include <unordered_map>
#include <vector>

using I = __uint128_t;
using U = std::uint64_t;
constexpr int CAP=49, SMALL=8, BITS=20, SIZE=(1<<BITS), EPOWER=10;
struct Item {int cost,m; I d; U e; int t; U roots;};
struct Tail {
    I d;
    U e,roots;
    int cost,t,length;
    std::array<int,SMALL> idx;
    int high()const{return length ? idx[length-1] : -1;}
};
std::vector<Item> items;
std::vector<std::vector<int>> factors;
std::vector<Tail> tails;
std::vector<int> links,heads(SIZE);
I top[1000][CAP+1],power7[CAP-13],dm;
U em;
std::unordered_map<U,bool> parity;
std::vector<int> stage;
std::ofstream out;
U hits,pass,pass2;
int total;

void fill(Tail w,int start){
    tails.push_back(w);
    for(int i=start;i<(int)items.size();++i){
        auto [c,m,d,e,t,r] = items[i];
        if(w.cost+c>SMALL) break;
        Tail z=w;
        z.idx[z.length++]=i;
        z.cost+=c; z.d+=d; z.e+=e; z.t+=t; z.roots+=r;
        fill(z,i);
    }
}

// Hash collisions are checked against both exact residues and the cost.
int bucket(int a,I d,U e){
    U h=U(d) ^ (U(d>>64)*0x83508f29b8df7237ULL);
    h ^= (e*0xbe682af22846d403ULL)^(U(a)*0x967a4710335a786dULL);
    h ^= h>>31; h*=0x89de2bef913a5c01ULL;
    return (h^(h>>32))&(SIZE-1);
}

bool even_test(U roots){
    auto [it,inserted]=parity.emplace(roots,false);
    if(!inserted)return it->second;
    int z[CAP+1]={1},n=0;
    for(int x=0;x<7;x++){
        int b=(roots>>(8*x))&255;
        while(b--){
            ++n;
            for(int j=n;j>0;--j)z[j]=(x*z[j]+z[j-1])%7;
            z[0]=x*z[0]%7;
        }
    }
    assert(n==total);
    for(int j=2;j<n;j+=2)if(z[j])return false;
    return it->second=true;
}

bool second_digit(Tail const &tail){
    int z[CAP+1]={1},n=0;
    auto add=[&](int i){
        for(int x:factors[i]){
            ++n;
            for(int j=n;j>0;--j)z[j]=(x*z[j]+z[j-1])%49;
            z[0]=x*z[0]%49;
        }
    };
    for(int i:stage)add(i);
    for(int j=0;j<tail.length;j++)add(tail.idx[j]);
    assert(n==total);
    for(int j=2;j<n;j+=2)if((z[j]-7*n*z[j-1])%49!=0)return false;
    return true;
}

void scan(int k,int left,I d,U e,int t,U roots){
    if(left<=SMALL){
        const I want_d= d%dm ? dm-d%dm : 0;
        if(left && top[k+1][left]<(want_d?want_d:dm))return;
        const U want_e= e%em ? em-e%em : 0;
        for(int j=heads[bucket(left,want_d,want_e)];j!=-1;j=links[j]){
            auto const &z=tails[j];
            if(z.high()>k)break;
            if(z.cost!=left || z.e%em!=want_e || z.d%dm!=want_d)continue;
            ++hits;
            // This entire branch assumes the final t>0, even if all t
            // currently counted in the positive-cost part are zero.
            if(!even_test(roots+z.roots))continue;
            ++pass;
            if(!second_digit(z))continue;
            ++pass2;
            out<<total;
            for(int i:stage)out<<' '<<items[i].m;
            for(int i=z.length-1;i>=0;i--)out<<' '<<items[z.idx[i]].m;
            out<<'\n';
        }
        return;
    }
    const I step=dm-d%dm;
    while(k>=0 && top[k+1][left]>=step){
        auto [c,m,u,v,b,r]=items[k];
        if(c<=left){
            stage.push_back(k);
            scan(k,left-c,d+u,e+v,t+b,roots+r);
            stage.pop_back();
        }
        --k;
    }
}

int main(){
    std::ifstream in("catalog.txt");
    assert(in);
    int a,m,t; U e,r;std::string s;
    while(in>>a>>m>>s>>e>>t>>r){
        I d=0;
        for(char ch:s)d=d*10+(ch-'0');
        assert(d>0 && d<(I(1)<<110) && a<=CAP && e<282475249);
        if(!items.empty())assert(a>=items.back().cost);
        items.push_back({a,m,d,e,t,r});
        int inv=1;
        while(m*inv%49!=1)++inv;
        std::vector<int> roots;
        for(int i=1;7*i<m;i++)if(std::gcd(i,m)==1)roots.push_back(i*inv%49);
        assert((int)roots.size()==a);
        U packed=0;
        for(int x:roots)packed+=U(1)<<(8*(x%7));
        assert(packed==r);
        factors.push_back(roots);
    }
    assert(in.eof() && items.size()==554);
    out.open("two_rows.txt"); assert(out);
    power7[0]=1;for(int i=1;i<=CAP-14;i++)power7[i]=power7[i-1]*7;
    for(int k=0;k<(int)items.size();k++){
        auto [c,m,d,e,t,r]=items[k];
        for(int j=1;j<=CAP;j++){
            top[k+1][j]=top[k][j];
            if(j>=c)top[k+1][j]=std::max(top[k+1][j],top[k+1][j-c]+d);
        }
    }
    fill(Tail{},0);
    std::stable_sort(tails.begin(),tails.end(),[](auto const &x,auto const &y){return x.high()<y.high();});
    links.resize(tails.size());
    std::cout<<"catalog "<<items.size()<<" tails "<<tails.size()<<std::endl;
    std::cout<<"cost DE mod7 mod49"<<std::endl;
    for(total=CAP;total>=6;--total){
        dm=power7[std::max(0,total-14)];
        em=U(power7[std::clamp(total-12,0,EPOWER)]);
        std::fill(heads.begin(),heads.end(),-1);
        // Reverse insertion gives increasing highest index in each bucket.
        for(int j=(int)tails.size()-1;j>=0;--j){
            auto const &z=tails[j];
            const int y=bucket(z.cost,z.d%dm,z.e%em);
            links[j]=heads[y]; heads[y]=j;
        }
        hits=pass=pass2=0;
        parity.clear();
        scan((int)items.size()-1,total,0,0,0,0);
        std::cout<<total<<" "<<hits<<" "<<pass<<" "<<pass2<<std::endl;
    }
    out.close(); assert(out);
}
