#pragma once
#include "phase1_codec.hpp"
#include <istream>
namespace phase1 {
struct OrbitTables {
    std::vector<unsigned short> block;
    std::vector<unsigned char> transport;
    std::vector<Lut> sym;
    std::vector<std::vector<unsigned>> nontrivial;
    std::vector<unsigned> exceptional;
    std::vector<U64> offset;
    std::array<U64,13> rawHistogram{};
    std::vector<unsigned char> counts;
    std::array<int,32768> br{};
    // Optional minimum over all 35 virtual internal splits, stored as two nibbles.
    std::vector<unsigned char> splitMinimum;
    bool keepMinimum;

    // The input payload has one byte per (A,B,C) orbit: low/high nibbles for
    // the two physical parities. Store cumulative bad-split counts at d=6..11.
    explicit OrbitTables(std::istream& in,const Codec& codec,std::istream* extra=nullptr,int bit=0,bool minimum=false):block(1u<<24),transport(1u<<24,255),keepMinimum(minimum) {
        for(const auto& p:codec.group)sym.emplace_back(p);
        for(unsigned i=0;i<codec.bs.size();++i)br[codec.bs[i]]=int(i);
        for(Mask a:combinations(24,8)){
            if(transport[a]!=255)continue;
            const unsigned id=offset.size();std::vector<int> stabilizer;
            for(unsigned g=0;g<codec.group.size();++g){
                // g maps the orbit member back TO the canonical a.
                const auto& p=codec.group[g]; Mask member=0;
                for(int s=0;s<24;++s)if(a&(1u<<p[s]))member|=1u<<s;
                if(member==a)stabilizer.push_back(g);
                if(transport[member]==255){transport[member]=g;block[member]=id;}
            }
            std::vector<int> canonical;
            std::vector<unsigned> bmin;
            if(stabilizer.size()!=1){
                canonical=codec.tails(a,stabilizer);bmin.resize(nb);
                for(int b=0;b<nb;++b){
                    Mask v=deposit(codec.bs[b],full^a);int m=b;
                    for(int g:stabilizer){Mask img=half(sym[g](v),full^a);m=std::min(m,br[extract(img,full^a)]);}
                    bmin[b]=unsigned(m);
                }
            }
            const int n=canonical.empty()?pairs:int(canonical.size());
            std::vector<unsigned char> distances(n);
            in.read(reinterpret_cast<char*>(distances.data()),n);check(bool(in),"truncated distance block");
            if(extra){
                std::vector<unsigned char> flags(n);extra->read(reinterpret_cast<char*>(flags.data()),n);check(bool(*extra),"truncated coverage block");
                for(int j=0;j<n;++j)for(int p=0;p<2;++p)if(flags[j]&(1u<<(4*p+bit)))distances[j]&=~(15u<<(4*p));
            }
            offset.push_back(counts.size());exceptional.push_back(bmin.empty()?~0u:unsigned(nontrivial.size()));
            if(!bmin.empty())nontrivial.push_back(std::move(bmin));
            // Density by ordinary B rank; for nonminimal B the lookup uses bmin.
            counts.resize(counts.size()+size_t(nb)*12,0);
            if(keepMinimum)splitMinimum.resize(splitMinimum.size()+nb,255);
            if(stabilizer.size()==1){
                for(int j=0;j<n;++j)accumulate(id,j/nc,distances[j],1,48);
            } else {
                // Remaining stabilizer may permute C even once B is canonical.
                // Weight the representative C by its orbit under Stab(A,B).
                int previous=-1; std::vector<int> fix;
                for(int j=0;j<n;++j){int tail=canonical[j],b=tail/nc,c=tail%nc;
                    if(b!=previous){
                        fix.clear();Mask v=deposit(codec.bs[b],full^a);
                        for(int g:stabilizer)if(half(sym[g](v),full^a)==v)fix.push_back(g);
                        previous=b;
                    }
                    auto v=deposit(codec.cs[c],a);int f=0;
                    for(int g:fix) f+=half(sym[g](v),a)==v;
                    check(f>0,"invalid stabilizer");
                    accumulate(id,b,distances[j],int(fix.size())/f,48/f);
                }
            }
        }
        check(offset.size()==15582&&in.peek()==EOF,"canonical table shape");
    }
    void accumulate(unsigned id,int b,int code,int localWeight,int orbitWeight){
        for(int p=0;p<2;++p){int d=(code>>(4*p))&15;check(d<=12,"distance outside proved range");rawHistogram[d]+=orbitWeight;
            auto pos=offset[id]+b*12+p*6;
            if(keepMinimum) { auto& v=splitMinimum[offset[id]/12+b]; unsigned shift=4*p;
                if(d<int((v>>shift)&15)) v=(v&~(15u<<shift))|(unsigned(d)<<shift); }
            // Count the splits strictly beyond each cutoff, not the good ones.
            for(int cut=6;cut<=11&&cut<d;++cut)counts[pos+cut-6]+=localWeight;
        }
    }
    const unsigned char* bucket(Mask a,Mask b) const {
        unsigned id=block[a],g=transport[a]; Mask ca=sym[g](a),cb=half(sym[g](b),full^ca);
        unsigned rank=unsigned(br[extract(cb,full^ca)]);
        if(exceptional[id]!=~0u)rank=nontrivial[exceptional[id]][rank];
        return counts.data()+offset[id]+12*rank;
    }
};
}
