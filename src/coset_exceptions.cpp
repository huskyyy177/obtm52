// Shortest outer bridges to the half-turn subgroup. Per right coset K*a,
// carry the exceptions h for which EVERY shortest bridge of h*a hits D.
// On its spanning-tree edge a child inherits its parent's mask (same h).
// Subsequent shortest edges intersect translated masks, hence <= |D| bits.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <unordered_map>
#include <vector>
#include <bit>

using P=std::array<uint8_t,54>;
using U=uint32_t;
P id; std::array<P,18> moves;
P mul(P const& a,P const& b){P c;for(int i=0;i<54;++i)c[i]=a[b[i]];return c;}
P inverse(P const& a){P b;for(int i=0;i<54;++i)b[a[i]]=i;return b;}
struct Hash{size_t operator()(P const& p)const noexcept{uint64_t h=14695981039346656037ull;for(auto v:p)h=(h^v)*1099511628211ull;return h;}};
P read(){P p;for(auto& x:p){int v=-1;if(!(std::cin>>v)||v<0||v>=54)throw std::runtime_error("bad permutation");x=v;}
    auto s=p;std::sort(s.begin(),s.end());if(s!=id)throw std::runtime_error("non-bijection");return p;}
struct Level{int base;std::vector<std::pair<int,P>> trans;};
struct Normalizer{
    std::vector<Level> levels;
    explicit Normalizer(std::vector<P> k){while(k.size()>1){int b=0;while(k.back()[b]==b)++b;
        std::array<bool,54> used{}; Level l{b,{}};std::vector<P> stab;
        for(auto& g:k){if(!used[g[b]]){used[g[b]]=true;l.trans.emplace_back(g[b],g);}if(g[b]==b)stab.push_back(g);}
        if(stab.size()*l.trans.size()!=k.size())throw std::runtime_error("orbit size");
        levels.push_back(std::move(l));k=std::move(stab);}}
    P operator()(P x)const{for(auto& l:levels){auto best=&l.trans[0];
        for(auto& t:l.trans)if(x[t.first]<x[best->first])best=&t;
        if(best->first!=l.base)x=mul(x,best->second);}return x;}
};
struct Node{P rep,canonicalInverse;U bad;};
struct Search{
    std::vector<Node> nodes;std::vector<U> hash;
    std::unordered_map<P,std::vector<std::pair<U,U>>,Hash> overlaps;
    std::unordered_map<P,U,Hash> group;
    std::vector<P> subgroup{id},bad;
    explicit Search(int depth){
        unsigned cap=depth==7?26:depth==6?23:depth==5?19:17;
        hash.resize(1u<<cap);nodes.reserve(hash.size()/2);
        group.emplace(id,0);
        for(size_t i=0;i<subgroup.size();++i)for(int m=1;m<18;m+=3){auto y=mul(subgroup[i],moves[m]);
            if(group.emplace(y,U(subgroup.size())).second)subgroup.push_back(y);}
        if(group.size()!=663552)throw std::runtime_error("K size");
        int n=-1;if(!(std::cin>>n)||n<1||n>31)throw std::runtime_error("exception count");
        for(int i=0;i<n;++i){auto h=read();if(!group.contains(h)||std::find(bad.begin(),bad.end(),h)!=bad.end())throw std::runtime_error("invalid D");bad.push_back(h);}
        for(U i=0;i<bad.size();++i)for(U j=0;j<bad.size();++j)
            overlaps[mul(inverse(bad[i]),bad[j])].emplace_back(1u<<i,1u<<j);
    }
    U slot(P const& p)const{U m=U(hash.size()-1), j=U(Hash{}(p))&m;
        while(hash[j] && nodes[hash[j]-1].canonicalInverse!=p)j=(j+1)&m;
        return j;}
    void run(int depth){Normalizer canon(subgroup);std::array<P,18> mi;for(int m=0;m<18;++m)mi[m]=inverse(moves[m]);
        nodes.push_back({id,canon(id),(1u<<bad.size())-1});hash[slot(nodes[0].canonicalInverse)]=1;
        U lo=0,hi=1;
        for(int d=0;d<=depth;++d){
            uint64_t complete=0,exceptionCount=0;std::array<uint64_t,32> hist{};
            for(U i=lo;i<hi;++i){auto n=std::popcount(nodes[i].bad);complete+=n==0;exceptionCount+=n;++hist[n];}
            std::cout<<d<<' '<<hi-lo<<' '<<complete<<' '<<exceptionCount;for(U j=0;j<=bad.size();++j)std::cout<<' '<<hist[j];std::cout<<'\n'<<std::flush;
            if(d==depth)break;
            for(U i=lo;i<hi;++i){auto parent=nodes[i];
                for(int m=0;m<18;++m){auto c=canon(mul(mi[m],parent.canonicalInverse));U s=slot(c);
                    if(!hash[s]){if(nodes.size()*10>=hash.size()*8)throw std::runtime_error("index capacity");
                        nodes.push_back({mul(parent.rep,moves[m]),c,parent.bad});hash[s]=U(nodes.size());continue;}
                    U j=hash[s]-1;if(j<hi||!nodes[j].bad)continue;
                    if(!parent.bad){nodes[j].bad=0;continue;}
                    auto delta=mul(nodes[j].rep,inverse(mul(parent.rep,moves[m])));
                    if(!group.contains(delta))throw std::runtime_error("false quotient identification");
                    if(delta==id){nodes[j].bad&=parent.bad;continue;}
                    U mask=0;auto it=overlaps.find(delta);
                    if(it!=overlaps.end())for(auto [from,to]:it->second)if(parent.bad&to)mask|=from;
                    nodes[j].bad&=mask;
                }
            }
            lo=hi;hi=U(nodes.size());
        }
    }
};
int main(int argc,char** argv){try{for(int i=0;i<54;++i)id[i]=i;
    if(argc!=2)throw std::runtime_error("expected radius");
    int d=std::stoi(argv[1]);if(d<0||d>7)throw std::runtime_error("radius 0..7");
    for(auto& m:moves)m=read();
    Search s(d);s.run(d);
}catch(std::exception const& e){std::cerr<<e.what()<<'\n';return 1;}}
