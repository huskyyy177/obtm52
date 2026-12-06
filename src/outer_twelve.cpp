// Exact HTM membership in B(12) for supplied targets. The 54 bytes are
// distinct facelet labels. A fingerprint selects candidates, never equality.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>

using P=std::array<uint8_t,54>;
using Word=std::vector<int>;
P id; std::array<P,18> moves;
P mul(const P& x,const P& y){P z;for(int i=0;i<54;++i)z[i]=x[y[i]];return z;}
P inv(const P& x){P y;for(int i=0;i<54;++i)y[x[i]]=i;return y;}
uint64_t mix(const P& p){uint64_t h=14695981039346656037ull;for(auto x:p)h=(h^x)*1099511628211ull;return h;}
void read(P& p){for(auto& x:p){int n=-1;if(!(std::cin>>n)||n<0||n>=54)throw std::runtime_error("byte range");x=n;}
    auto copy=p;std::sort(copy.begin(),copy.end());if(copy!=id)throw std::runtime_error("permutation");}
int inverse_move(int m){return m-m%3+2-m%3;}
Word decode(uint32_t code){Word w;while(code!=1){w.push_back(code%32);code/=32;}
    std::reverse(w.begin(),w.end());return w;}
P run(const Word& w){P x=id;for(auto m:w)x=mul(x,moves[m]);return x;}
struct Entry{uint64_t hash;uint32_t code;};
std::vector<Entry> entries; std::vector<uint32_t> table(1u<<24); std::vector<P> targets;
std::vector<Word> best;std::vector<uint64_t> tested;
template<class F>void walk(const P& p,int last,int left,uint32_t code,F& visit){
    visit(p,code);
    if(left==0)return;
    for(int m=0;m<18;++m){int face=m/3;
        if(last>=0 && (face==last || (face%3==last%3 && face<last)))continue;
        walk(mul(p,moves[m]),face,left-1,32*code+uint32_t(m),visit);
    }
}
int main(){try{
    for(int j=0;j<54;++j)id[j]=j;
    for(auto& m:moves)read(m);
    int n=-1;if(!(std::cin>>n)||n<1||n>24)throw std::runtime_error("target count");
    targets.resize(n);for(auto& p:targets)read(p);best.resize(n);tested.resize(n);
    entries.reserve(8500000);uint32_t mask=uint32_t(table.size()-1);
    auto store=[&](const P& p,uint32_t code){uint64_t h=mix(p);uint32_t j=uint32_t(h)&mask;
        for(;table[j];j=(j+1)&mask){auto e=entries[table[j]-1];if(e.hash==h && run(decode(e.code))==p){
            if(code<e.code)entries[table[j]-1].code=code;
            return;}}
        entries.push_back({h,code});table[j]=uint32_t(entries.size());};
    walk(id,-1,6,1,store);if(entries.size()!=8240087)throw std::runtime_error("wrong size B6: "+std::to_string(entries.size()));
    for(int i=0;i<n;++i){
        auto probe=[&](const P& s,uint32_t code){++tested[i];auto prefix=mul(targets[i],inv(s));uint64_t h=mix(prefix);
            for(uint32_t j=uint32_t(h)&mask;table[j];j=(j+1)&mask){auto e=entries[table[j]-1];if(e.hash!=h)continue;
                auto w=decode(e.code);if(run(w)!=prefix)continue;auto suffix=decode(code);w.insert(w.end(),suffix.begin(),suffix.end());
                if(best[i].empty()||w.size()<best[i].size())best[i]=w;
                return;}};
        walk(id,-1,6,1,probe);
        std::cout<<i<<' '<<entries.size()<<' '<<tested[i]<<' ';
        if(best[i].empty())std::cout<<"MISS";else{if(run(best[i])!=targets[i])throw std::runtime_error("word replay");
            std::cout<<"HIT";for(int m:best[i])std::cout<<' '<<m;}
        std::cout<<'\n'<<std::flush;
    }
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
