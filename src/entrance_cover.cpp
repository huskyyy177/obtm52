// Intersect all pulled-back six-move exception sets on each centre sphere.
// The six sets are read in an even wing frame. A route may be odd before
// normalization, but both comparisons always take place in even end frames.
#include "wing_matching.hpp"
#include <fstream>
#include <iostream>
#include <map>
#include <unordered_set>
using namespace wingmatching;
namespace {
constexpr std::array<int,6> codes{0,18,28,46,54,56};
using Route=std::pair<int, Perm>; using Key=std::pair<int,int>;
Mate lift(const Mate& mate,const Perm& move) {
    Mate result{}; for(unsigned i=0;i<24;++i) result[move[i]]=move[mate[i]]; return result;
}
Perm inverse(const Perm& t) { Perm s{}; for(int j=0;j<24;++j)s[t[j]]=j; return s; }
}
int main(int argc,char**argv){try{
    check(argc==5 || argc==6,"args: exception-dir routes input-depth output [terminal-shell]");
    int terminal=argc==6?std::stoi(argv[5]):0;
    check(terminal>=0 && terminal<=3,"terminal shell range"); std::string dir=argv[1];
    std::map<int,std::unordered_set<U64>> bad;
    std::vector<int> kinds(codes.begin(),codes.end());if(terminal){kinds.clear();for(int i=0;i<std::array<int,4>{6,9,41,406}[terminal];++i)kinds.push_back(i); }
    for(int c:kinds) {
        std::string prefix=terminal ? "/sphere"+std::to_string(terminal)+"-bad-" : "/free-bad-";
        std::ifstream in(dir+prefix+std::to_string(c)+".u64",std::ios::binary);
        check(bool(in),"exception set unavailable"); U64 r;
        bad[c]; while(in.read(reinterpret_cast<char*>(&r),sizeof r))check(bad[c].insert(r).second,"duplicate rank");
        check(in.eof()&&in.gcount()==0,"truncated exceptions");
    }
    int maxDepth=std::stoi(argv[3]); std::ifstream in(argv[2]);int d,i,len,c;std::map<Key,std::vector<Route>> routes;
    while(in>>d>>i>>len>>c){Perm t{}; Mask used=0;for(auto& j:t){in>>j;check(j>=0&&j<24,"bad slot");used|=1u<<j;}
        check(in && used==full && len==d-terminal && bad.contains(c),"route length, code or transfer");
        if(d<=maxDepth)routes[{d,i}].emplace_back(c,t);
    }
    check(in.eof() && !routes.empty(),"missing route file");std::ofstream out(argv[4]);check(bool(out),"output");
    for(auto& [k,words]:routes) {
        std::stable_sort(words.begin(),words.end(),[&](const Route& a,const Route& b){return bad[a.first].size()<bad[b.first].size();});
        // Work in the start frame. Produce every exception of the smallest
        // end block, then remove failures as soon as any other route solves it.
        const auto& first=words.front();const auto back=inverse(first.second);
        std::vector<Mate> survivors;
        for(U64 r:bad[first.first])survivors.push_back(lift(unrank(r),back));
        for(size_t j=1;j<words.size() && !survivors.empty();++j){
            const auto& [code,t]=words[j]; const auto& b=bad.at(code);
            std::erase_if(survivors,[&](const Mate& m){return !b.contains(rank(lift(m,t)));});
        }
        std::vector<U64> ranks;for(const Mate& m:survivors)ranks.push_back(rank(m));std::sort(ranks.begin(),ranks.end());
        out<<k.first<<' '<<k.second<<' '<<words.size()<<' '<<ranks.size();for(U64 r:ranks)out<<' '<<r;out<<'\n';
    }
    out.close();check(bool(out),"write intersections");
}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}}
