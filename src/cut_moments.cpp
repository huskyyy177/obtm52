// Exact first two incidence moments for a cut family at a physical centre
// representative. A matching count uses the same formula at either sign.
#include "geometry.hpp"
#include <fstream>
#include <iostream>
#if defined(__GNUC__) && (defined(__x86_64__) || defined(_M_X64))
#pragma GCC target("popcnt")
#endif
using namespace cube;
int main(int argc,char** argv){try{
    check(argc==3,"args: list of disjointly indexed cuts maximum cost");int limit=std::stoi(argv[2]);
    std::ifstream in(argv[1]);int i,d; Mask h;
    std::vector<Mask> rows;
    auto report=[&](int j){std::sort(rows.begin(),rows.end());
        check(std::adjacent_find(rows.begin(),rows.end())==rows.end(),"duplicate cut");std::array<U64,13> hist{};
        for(size_t u=0;u<rows.size();++u){std::array<unsigned,13> block{};
            for(size_t v=0;v<u;++v)++block[std::popcount(rows[u]&rows[v])];
            for(int k=0;k<13;++k)hist[k]+=block[k];
        }
        std::cout<<j<<' '<<rows.size();for(auto v:hist)std::cout<<' '<<v;std::cout<<'\n';rows.clear();
    };
    int current=-1;
    while(in>>i>>h>>d){check(i>=0&&std::popcount(h)==12&&half(h,full)==h,"invalid mask");
        if(i!=current){check(i==current+1,"nonconsecutive cut blocks");if(current>=0)report(current);current=i;}
        if(d<=limit)rows.push_back(h);
    }
    check(in.eof()&&current>=0,"cut input");report(current);
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
