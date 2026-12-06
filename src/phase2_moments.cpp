// Enumerate the exact phase-two return cuts. Reflection/cube rotations are
// absent from the search. The 23 fixed-frame generators come from geometry.
#include "geometry.hpp"
#include <fstream>
#if defined(__GNUC__) && (defined(__x86_64__) || defined(_M_X64))
#pragma GCC target("popcnt")
#endif
#include <iostream>
#include <unordered_set>
using namespace cube;
int main(int argc,char**argv){try{
    check(argc==4,"args: physical moves depth output masks");int depth=std::stoi(argv[2]);check(depth>=0&&depth<=6,"depth");
    std::ifstream in(argv[1]);std::vector<Lut> centres,wings;std::array<unsigned,23> parity{};
    for(int m=0;m<23;++m){Perm c{},w{};for(auto& i:c)in>>i;for(auto&i:w)in>>i;in>>parity[m];check(bool(in),"short geometry");centres.emplace_back(c);wings.emplace_back(w);}
    constexpr Mask ud=255,rl=0xff0000,others=full^rl,h0=4095;
    std::array<Mask,6> targets{};for(auto& c:targets)in>>c;check(bool(in),"missing targets");
    auto pack=[](Mask b,Mask c,unsigned p,Mask h){return (U64(b)<<33)|(U64(c>>16)<<25)|(U64(p)<<24)|h;};
    std::vector<U64> layer;std::unordered_set<U64> seen;std::array<std::set<Mask>,6> goods;
    for(Mask c:targets){auto root=pack(ud,c,0,h0);seen.insert(root);layer.push_back(root);}
    for(int d=0;d<=depth;++d){std::cout<<"L "<<d<<' '<<layer.size()<<std::endl;std::vector<U64> next;
        for(U64 key:layer){Mask b=Mask(key>>33), c=((key>>25)&255)<<16, h=key&full;unsigned p=(key>>24)&1;
            if(b==ud&&!p)for(unsigned i=0;i<6;++i)if(c==targets[i])goods[i].insert(h);
            if(d<depth)for(int m=0;m<23;++m){U64 child=pack(half(centres[m](b),others),half(centres[m](c),rl),p^parity[m],half(wings[m](h),full));
                if(seen.insert(child).second)next.push_back(child);}
        }
        layer.swap(next);
    }
    std::ofstream out(argv[3]);check(bool(out),"output masks");
    for(unsigned i=0;i<6;++i)for(auto mask:goods[i])out<<i<<' '<<mask<<'\n';
    check(bool(out),"write masks");
    for (unsigned i=0;i<6;++i) {
        std::vector<Mask> cuts(goods[i].begin(),goods[i].end());
        std::array<U64,13> pairs{};
        for (size_t j=0;j<cuts.size();++j) {
            std::array<unsigned,13> local{};
            for (size_t k=0;k<j;++k) ++local[std::popcount(cuts[j]&cuts[k])];
            for (int h=0;h<=12;++h) pairs[h]+=local[h];
        }
        std::cout<<"H "<<i<<' '<<cuts.size();for(U64 n:pairs)std::cout<<' '<<n;std::cout<<std::endl;
    }
}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}}
