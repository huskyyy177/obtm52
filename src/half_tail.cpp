// Find short HTM words with prescribed K (all six half turns) endpoints.
// For each full word of length <= 2*r reaching K, the two halves a,b^-1
// lie in the same right coset K*a = K*b. Match small balls by that test.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <unordered_map>
#include <vector>

using P=std::array<uint8_t,54>;
struct Hash { size_t operator()(P const& p)const noexcept {
    uint64_t a=14695981039346656037ull; for(auto v:p)a=(a^v)*1099511628211ull; return a;
}};
P mul(P const& a,P const& b){P c; for(int i=0;i<54;++i)c[i]=a[b[i]];return c;}
P inv(P const& a){P b;for(int i=0;i<54;++i)b[a[i]]=i;return b;}
struct Node {P p; uint32_t word; int len;};
int main(int argc,char** argv){try{
    if(argc!=2)throw std::runtime_error("radius 1..5");
    int r=std::stoi(argv[1]); if(r<1||r>5)throw std::runtime_error("radius 1..5");
    P id; for(unsigned i=0;i<54;++i)id[i]=i;
    std::array<P,18> mv;
    for(auto& m:mv){for(auto& x:m){int t=-1;if(!(std::cin>>t)||t<0||t>=54)throw std::runtime_error("bad input");x=t;}
        auto s=m;std::sort(s.begin(),s.end());if(s!=id)throw std::runtime_error("not a permutation");}
    std::vector<P> k{id}; std::vector<int> kd{0}; std::unordered_map<P,int,Hash> ki{{id,0}};
    for(size_t i=0;i<k.size();i++)for(int j=1;j<18;j+=3){auto y=mul(k[i],mv[j]);if(ki.emplace(y,int(k.size())).second){k.push_back(y);kd.push_back(kd[i]+1);}}
    if(k.size()!=663552)throw std::runtime_error("K size");
    // Stabilizer chain: canonicalize x^-1 under right multiplication by K.
    struct Level{int base; std::vector<std::pair<int,P>> trans;}; std::vector<Level> levels;
    std::vector<P> subgroup=k;
    while(subgroup.size()>1){int b=0;while(subgroup.back()[b]==b)++b;
        Level l{b,{}}; std::array<bool,54> used{};std::vector<P> sub;
        for(auto& g:subgroup){if(!used[g[b]]){used[g[b]]=true;l.trans.emplace_back(g[b],g);} if(g[b]==b)sub.push_back(g);}
        if(sub.size()*l.trans.size()!=subgroup.size())throw std::runtime_error("stabilizer");
        levels.push_back(std::move(l));subgroup=std::move(sub);}
    auto key=[&](P x){x=inv(x);for(auto& l:levels){auto const* best=&l.trans[0];for(auto& t:l.trans)if(x[t.first]<x[best->first])best=&t;
        if(best->first!=l.base)x=mul(x,best->second);}return x;};
    std::vector<Node> ball{{id,0,0}}; std::unordered_map<P,int,Hash> seen{{id,0}};
    for(size_t i=0;i<ball.size();++i){auto n=ball[i];if(n.len==r)break;for(int m=0;m<18;++m){auto y=mul(n.p,mv[m]);
        if(seen.emplace(y,0).second)ball.push_back({y,32*n.word+uint32_t(m),n.len+1});}}
    static int const sizes[]={1,19,262,3502,46741,621649};
    if(ball.size()!=size_t(sizes[r]))throw std::runtime_error("outer ball size");
    std::unordered_map<P,std::vector<int>,Hash> cos;
    for(size_t i=0;i<ball.size();++i)cos[key(ball[i].p)].push_back(int(i));
    std::vector<int> best=kd; std::vector<std::pair<int,int>> pair(k.size(),{-1,-1});
    for(auto& item:cos){auto& v=item.second;for(int j:v){auto bj=inv(ball[j].p);
        for(int i:v){auto h=mul(ball[i].p,bj); auto it=ki.find(h);if(it==ki.end())throw std::runtime_error("false coset equality");
            int n=ball[i].len+ball[j].len, t=it->second;if(n<best[t]){best[t]=n;pair[t]={i,j};}}}}
    // Export reference labels, not just BFS indices. Python replays every word.
    std::cout<<ball.size()<<' '<<cos.size()<<'\n';
    auto decode=[](Node n){std::vector<int> w(n.len);for(int i=n.len-1;i>=0;--i){w[i]=int(n.word%32);n.word/=32;}return w;};
    for(size_t k0=0;k0<k.size();++k0){auto [a,b]=pair[k0];if(a<0)continue;auto w=decode(ball[a]), v=decode(ball[b]);
        for(auto i=v.rbegin();i!=v.rend();++i)w.push_back(*i-*i%3+2-*i%3);
        for(auto x:k[k0])std::cout<<int(x)<<' ';
        std::cout<<':';for(int m:w)std::cout<<' '<<m;std::cout<<'\n';}
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
