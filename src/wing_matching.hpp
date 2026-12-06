#pragma once
#include "geometry.hpp"
namespace wingmatching {
using namespace cube;
constexpr U64 matchings = 316234143225ull;
using Mate = std::array<unsigned,24>;
inline Mate unrank(U64 r) {
    check(r < matchings, "matching rank out of range");
    std::array<unsigned,12> digit{};
    for (int i=11; i>=0; --i) { unsigned base=23-2*i; digit[i]=unsigned(r%base); r/=base; }
    Mate out{}; Mask free=full;
    for (unsigned d : digit) {
        unsigned x=std::countr_zero(free); free &= free-1;
        Mask a=free; for (unsigned i=0; i<d; ++i) a &= a-1;
        unsigned y=std::countr_zero(a); free ^= 1u<<y; out[x]=y; out[y]=x;
    }
    return out;
}
inline int sign(const std::array<unsigned,24>& a) {
    unsigned parity=0; Mask used=0;
    for (auto x:a) { parity ^= std::popcount(used >> x)&1; used |= 1u<<x; }
    return int(parity);
}
template<class Value> unsigned hits(const Mate& mate, const std::vector<Value>& cuts, int desired=0) {
    std::array<Mask,12> edge{}; std::array<unsigned,24> order{};
    Mask h=0; int j=0;
    for (unsigned i=0;i<24;++i) if (i<mate[i]) {
        h|=1u<<i; edge[j]=(1u<<i)|(1u<<mate[i]); order[j]=i; order[j+12]=mate[i]; ++j;
    }
    // Fix pair 11, then solve the sign equation for pair 10. Gray-code
    // transitions switch two pairs and enumerate all 1,024 legal cuts.
    if (sign(order)!=desired) h^=edge[10];
    unsigned found=cuts[half(h,full)];
    for (unsigned t=1;t<1024;++t) {
        h ^= edge[std::countr_zero(t)] ^ edge[10]; found |= cuts[half(h,full)];
    }
    return found;
}
inline U64 rank(const Mate& p) {
    Mask avail=full; U64 r=0;
    for(int i=0;i<12;++i) {
        unsigned x=std::countr_zero(avail);
        check(x<24,"exhausted matching rank"); unsigned y=p.at(x); avail &= avail-1;
        check((avail & (1u<<y)) && p[y]==x, "invalid matching");
        r=r*(23-2*i)+std::popcount(avail&((1u<<y)-1)); avail ^= 1u<<y;
    }
    return r;
}
}
