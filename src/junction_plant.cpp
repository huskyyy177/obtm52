// Begin at a short physical word and extend it with stage-3 moves. Deciding
// membership in the supplied L16 fragment needs all 63 bits of the joint key.
#include "junction_geometry.hpp"
#include <algorithm>
#include <iostream>
#include <map>
#include <random>
#include <vector>
using namespace junction;
struct Target {
    std::vector<U64> keys; std::vector<unsigned> id; size_t mask;
    explicit Target(const char* file){
        std::ifstream in(file,std::ios::binary|std::ios::ate);check(bool(in),"candidate file");
        auto bytes=in.tellg();check(bytes>0 && bytes%8==0,"truncated candidates");
        size_t n=size_t(bytes)/8,cap=1;while(2*n>cap)cap*=2;
        keys.resize(cap);id.resize(cap);mask=cap-1;in.seekg(0);
        for(unsigned i=0;i<n;++i){U64 k=0;in.read(reinterpret_cast<char*>(&k),8);
            check(bool(in) && k!=0,"invalid candidate key");size_t slot=hash64(k)&mask;
            while(keys[slot]){check(keys[slot]!=k,"duplicate candidate");slot=(slot+1)&mask;}
            keys[slot]=k;id[slot]=i;}
    }
    int index(U64 key)const{size_t i=hash64(key)&mask;
        while(keys[i]){if(keys[i]==key)return int(id[i]);i=(i+1)&mask;}
        return -1;
    }
};
struct Plant {
    const Target& target; int seedID; std::vector<int> word;
    std::map<std::pair<int,int>,std::vector<int>> hits;U64 visited=0;
    void walk(U64 k,int last,int left){
        ++visited;
        if(word.size()>=9){int i=target.index(k);
            if(i>=0)hits.try_emplace({seedID,i},word);}
        if(left==0)return;
        auto p=unpack(k);
        for(int m=0;m<int(NM);++m){
            if(last>=0 && axis[m]==axis[last] && family[m]<=family[last])continue;
            word.push_back(m);walk(step(p,k&32767,m),m,left-1);word.pop_back();
        }
    }
};
int main(int argc,char**argv){try{
    check(argc==6,"args: moves L16keys seeds number-of-prefixes random-depth");load(argv[1]);
    Target target(argv[2]);std::ifstream file(argv[3]);std::vector<U64> seeds;U64 k;
    while(file>>k)seeds.push_back(k);
    check(!seeds.empty() && file.eof(),"seeds");
    int count=std::stoi(argv[4]),prefix=std::stoi(argv[5]);check(count>0&&prefix>=5&&prefix<=9,"settings");
    std::mt19937 generator(1372901);Plant plant{target,0,{},{},0};
    for(int row=0;row<count;++row){
        plant.seedID=int(generator()%seeds.size());U64 state=seeds[plant.seedID];
        plant.word.clear();int last=-1;
        for(int i=0;i<prefix;++i){int m;
            do{m=int(generator()%NM);}while(last>=0 && axis[m]==axis[last]&&family[m]<=family[last]);
            state=step(unpack(state),state&32767,m);plant.word.push_back(m);last=m;}
        plant.walk(state,last,4);
    }
    for(const auto& entry:plant.hits){std::cout<<entry.first.first<<' '<<entry.first.second;
        for(int m:entry.second)std::cout<<' '<<m;
        std::cout<<'\n';}
    std::cerr<<"visited "<<plant.visited<<" hits "<<plant.hits.size()<<'\n';
}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}}
