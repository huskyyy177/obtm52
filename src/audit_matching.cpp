// Independent consumer of a directly replayed cut bitmap. No producer headers.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace {
using Mask=std::uint32_t;
constexpr Mask all=0xffffff, extent=1u<<23;
using Domains=std::array<unsigned,12>;
struct Oracle {
    const std::vector<std::uint8_t>& covered;
    Mask h;
    std::array<Mask,12> inside{},outside{};
    std::array<std::array<std::array<std::uint16_t,12>,12>,4> cache;
    Oracle(const std::vector<std::uint8_t>& bits,Mask mask):covered(bits),h(mask) {
        int i=0,j=0;
        for (Mask b=1u<<23;b;b>>=1) {
            if (h&b) inside[i++]=b; else outside[j++]=b;
        }
        for (auto& plane:cache) for (auto& line:plane) line.fill(65535);
    }
    unsigned compatible(int a,int y,int b) {
        auto& saved=cache[a][y][b];
        if (saved!=65535) return saved;
        Mask base=h^inside[a]^inside[b]^outside[y]; unsigned ok=0;
        for (int z=0;z<12;++z) if (z!=y) {
            Mask t=base^outside[z];
            if (!covered[std::min(t,all^t)]) ok|=1u<<z;
        }
        saved=static_cast<std::uint16_t>(ok); return ok;
    }
    bool possible(int a,const Domains& before) {
        if (a==4) return true;
        for (unsigned choices=before[a]; choices;choices&=choices-1) {
            int y=std::countr_zero(choices); Domains after{}; unsigned pool=0;
            bool viable=true;
            for (int b=a+1;b<12;++b) {
                after[b]=before[b]&compatible(a,y,b);
                if (!after[b]) {viable=false;break;}
                pool|=after[b];
            }
            // Distinct mates must still exist for all the remaining pairs.
            if (viable && std::popcount(pool)>=11-a && possible(a+1,after)) return true;
        }
        return false;
    }
};
}
int main(int argc,char** argv) {
    try {
        if (argc!=2) throw std::runtime_error("usage: audit_matching COVERED_BITMAP");
        std::ifstream in(argv[1],std::ios::binary);
        std::vector<std::uint8_t> bits(extent);
        if (!in.read(reinterpret_cast<char*>(bits.data()),extent) || in.peek()!=EOF)
            throw std::runtime_error("invalid bitmap size");
        std::vector<Mask> pending;
        for (Mask h=0;h<extent;++h) {
            if (bits[h]>1 || (bits[h] && std::popcount(h)!=12)) throw std::runtime_error("invalid covered cut");
            if (!bits[h] && std::popcount(h)==12) pending.push_back(h);
        }
        Domains unrestricted; unrestricted.fill(4095);
        std::cout<<pending.size();
        while (pending.size()>=1024) {
            std::vector<Mask> next;
            // Descending order, in-place sound eliminations, fixed anchors,
            // unlike the producer's simultaneous rounds and adaptive anchors.
            for (auto it=pending.rbegin();it!=pending.rend();++it) {
                Oracle o(bits,*it);
                if (o.possible(0,unrestricted)) next.push_back(*it); else bits[*it]=1;
            }
            std::cout<<' '<<next.size();
            if (next.size()==pending.size()) break;
            pending.swap(next);
        }
        std::cout<<'\n'; return pending.size()<1024 ? 0 : 2;
    } catch (const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
}
