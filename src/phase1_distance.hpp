#pragma once
#include "phase1_codec.hpp"
#include <fstream>
#if defined(__GNUC__) && (defined(__x86_64__) || defined(_M_X64))
#include <immintrin.h>
#endif

namespace phase1 {
#if defined(__GNUC__) && (defined(__x86_64__) || defined(_M_X64))
__attribute__((target("bmi2"))) inline Mask subset_bits(Mask value, Mask inside) { return _pext_u32(value,inside); }
#else
inline Mask subset_bits(Mask value, Mask inside) { return extract(value,inside); }
#endif
// Address the two parity nibbles for an arbitrary physical (A,B,C) triple.
// A spatial symmetry brings A to its representative. For exceptional A the
// orbit of either tail is looked up under the full stabilizer of that A.
struct DistanceTable {
    Codec codec;
    std::vector<Lut> spatial;
    std::vector<unsigned char> toCanonical=std::vector<unsigned char>(1u<<24,255);
    std::vector<unsigned short> block=std::vector<unsigned short>(1u<<24);
    struct Segment { U64 offset; int special; };
    std::vector<Segment> segments;
    std::vector<std::vector<int>> ranks;
    std::vector<unsigned char> bytes;
    explicit DistanceTable(const char* file) {
        for(const auto& g:codec.group)spatial.emplace_back(g);
        std::ifstream in(file,std::ios::binary);std::array<char,208> header{};
        in.read(header.data(),header.size());check(in && std::string(header.data(),14)=="E4P1DISTANCEv1","phase-1 table header");
        std::vector<int> inverse;
        for(const auto& p:codec.group){Perm q{};for(int j=0;j<24;++j)q[p[j]]=j;
            inverse.push_back(int(std::find(codec.group.begin(),codec.group.end(),q)-codec.group.begin()));}
        U64 offset=0;
        for(Mask a:combinations(24,8)){
            if(toCanonical[a]!=255)continue;
            std::vector<int> stabilizer;unsigned short base=static_cast<unsigned short>(segments.size());
            for(int g=0;g<48;++g){Mask v=spatial[g](a);if(v==a)stabilizer.push_back(g);
                if(toCanonical[v]==255){toCanonical[v]=static_cast<unsigned char>(inverse[g]);block[v]=base;}}
            int special=-1;unsigned length=pairs;
            if(stabilizer.size()>1){
                auto tails=codec.tails(a,stabilizer); length=unsigned(tails.size());special=int(ranks.size());ranks.emplace_back(pairs,-1);
                auto& local=ranks.back();std::vector<std::vector<int>> moveB,moveC;
                for(int g:stabilizer){auto& mb=moveB.emplace_back();auto& mc=moveC.emplace_back();
                    for(Mask b:codec.bs)mb.push_back(codec.br[subset_bits(half(spatial[g](deposit(b,full^a)),full^a),full^a)]);
                    for(Mask c:codec.cs)mc.push_back(codec.cr[subset_bits(half(spatial[g](deposit(c,a)),a),a)]);}
                for(unsigned j=0;j<tails.size();++j)for(unsigned k=0;k<stabilizer.size();++k){
                    int i=moveB[k][tails[j]/nc]*nc+moveC[k][tails[j]%nc];
                    check(local[i]<0 || local[i]==int(j),"inconsistent canonical tail");local[i]=int(j);}
                check(std::find(local.begin(),local.end(),-1)==local.end(),"missing orbit tail");
            }
            segments.push_back({offset,special});offset+=length;
        }
        check(segments.size()==15582 && offset==3451245855ull,"distance index cardinality");
        bytes.resize(offset);
        for(size_t i=0;i<bytes.size();){size_t n=std::min<size_t>(1u<<25,bytes.size()-i);
            in.read(reinterpret_cast<char*>(bytes.data()+i),n);check(bool(in),"short distance payload");i+=n;}
        check(in.peek()==EOF,"oversized distance table");
    }
    U64 dense_id(Mask a,Mask bc,unsigned parity) const {
        const auto& g=spatial[toCanonical[a]];const auto& base=segments[block[a]];
        Mask v=g(bc);a=g(a);Mask inside=full^a;
        int j=codec.br[subset_bits(half(v&inside,inside),inside)]*nc+codec.cr[subset_bits(half(v&a,a),a)];
        if(base.special>=0)j=ranks[base.special][j];
        return 2*(base.offset+j)+parity;
    }
    unsigned distance(Mask a,Mask bc,unsigned parity) const {
        auto id=dense_id(a,bc,parity);return (bytes[id/2]>>(4*parity))&15;
    }
};
}
