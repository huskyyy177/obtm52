// A full reverse ball at the first-stage interface. Counts configurations,
// then expands unobserved centre splits on every possible distinguished axis.
#include "geometry.hpp"
#include <bit>
#include <fstream>
#include <immintrin.h>
#if defined(__GNUC__) && (defined(__x86_64__) || defined(_M_X64))
#pragma GCC target("bmi2")
#endif
#include <iostream>
#include <unordered_map>

using namespace cube;
struct Centers {
    Mask a, b, c;
    unsigned parity;
    bool operator==(const Centers&) const = default;
};
// Perfect ranks of fixed-weight subsets in colex order. The canonical
// complements exclude the top slot of the second and third local masks.
struct Codec {
    std::array<std::array<unsigned,9>,25> choose{};
    std::array<int,32768> bRank{};
    std::array<int,128> cRank{};
    Codec() {
        bRank.fill(-1); cRank.fill(-1);
        for (int n=0;n<=24;++n) {
            choose[n][0]=1;
            for (int j=1;j<=8 && j<=n;++j) choose[n][j]=choose[n-1][j-1]+choose[n-1][j];
        }
        int rank=0; for (Mask m:combinations(15,8)) bRank[m]=rank++;
        rank=0; for (Mask m:combinations(7,4)) cRank[m]=rank++;
    }
    U64 pack(const Centers& s) const {
        Mask v=s.a; unsigned aRank=0,j=1;
        while(v) { aRank+=choose[std::countr_zero(v)][j++]; v&=v-1; }
        unsigned b=_pext_u32(s.b,full^s.a),c=_pext_u32(s.c,s.a);
        return (((U64(aRank)<<13)|unsigned(bRank[b]))<<7) | (unsigned(cRank[c])<<1) | s.parity;
    }
    Centers unpack(U64 key) const {
        const static auto bs=combinations(15,8),cs=combinations(7,4);
        Mask a=0; unsigned rank=unsigned(key>>20);int k=23;
        for (int j=8;j>=1;--j) {
            while(choose[k][j]>rank)--k;
            a|=Mask(1)<<k; rank-=choose[k][j]; --k;
        }
        return {a,_pdep_u32(bs[(key>>7)&8191],full^a),_pdep_u32(cs[(key>>1)&63],a),unsigned(key&1)};
    }
};
int main(int argc,char** argv){try{
    check(argc==3,"args: geometry radius");int radius=std::stoi(argv[2]);check(radius>=0&&radius<=9,"radius range");
    std::ifstream in(argv[1]);std::vector<Lut> moves;std::vector<unsigned> signs;
    for(int m=0;m<36;++m){Perm p{};unsigned sign;for(int& x:p)in>>x; in>>sign;
        check(bool(in) && p==center_move(m) && sign<=1,"generator disagreement"); moves.emplace_back(p);signs.push_back(sign);}
    Codec codec;
    std::vector<U64> layer,all;
    Centers x{};
    while(in>>x.a>>x.b>>x.c>>x.parity) {
        U64 k=codec.pack(x);check(codec.unpack(k)==x,"target rank round trip");layer.push_back(k);
    }
    std::sort(layer.begin(),layer.end());check(in.eof()&&layer.size()==18&&std::adjacent_find(layer.begin(),layer.end())==layer.end(),"18 targets");
    all=layer;
    for(int d=0;d<=radius;++d){
        std::cout<<"L "<<d<<' '<<layer.size()<<' '<<all.size()<<std::endl;
        if(d==radius)break;
        std::vector<U64> raw; raw.reserve(layer.size()*36);
        for(U64 key:layer) {
            auto current=codec.unpack(key);
            for(int m=0;m<36;++m){auto& move=moves[m];Mask a=move(current.a);
                raw.push_back(codec.pack({a,half(move(current.b),full^a),half(move(current.c),a),current.parity^signs[m]}));
            }
        }
        std::sort(raw.begin(),raw.end());auto end=std::unique(raw.begin(),raw.end());
        std::vector<U64> next;
        std::set_difference(raw.begin(),end,all.begin(),all.end(),std::back_inserter(next));
        std::vector<U64>().swap(raw);
        std::vector<U64> unionOfLevels;unionOfLevels.reserve(all.size()+next.size());
        std::merge(next.begin(),next.end(),all.begin(),all.end(),std::back_inserter(unionOfLevels));
        all.swap(unionOfLevels);layer.swap(next);
    }
    // For each unordered triple of disjoint 8-sets, collect the marked
    // 4+4 splits already reached on its three axes, grouped by wing parity.
    using SplitSet=std::array<U64,3>;
    std::unordered_map<U64,SplitSet> groups;
    const auto split=combinations(7,4);std::array<unsigned,128> rank{};
    for(unsigned j=0;j<split.size();++j)rank[split[j]]=j;
    for(U64 id:all){
        const auto v=codec.unpack(id);
        std::array<Mask,3> axes{v.a,v.b,full^v.a^v.b};std::sort(axes.begin(),axes.end());
        U64 key=(U64(axes[0])<<25) | (U64(axes[1])<<1) | v.parity;
        auto i=std::find(axes.begin(),axes.end(),v.a)-axes.begin();auto c=extract(v.c,v.a);
        check(c<128&&std::popcount(c)==4,"split rank"); groups[key][i]|=U64(1)<<rank[c];
    }
    U64 covered=0,incidences=0;
    for(const auto& [key,choices]:groups){
        unsigned missing=1;
        for(U64 mask:choices){auto n=std::popcount(mask);incidences+=n;missing*=35-n;}
        covered+=35*35*35-missing;
    }
    check(incidences==all.size(),"orbit counting mismatch");
    std::cout<<"G "<<groups.size()<<' '<<incidences<<' '<<covered<<std::endl;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
