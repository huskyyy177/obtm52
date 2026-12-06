#pragma once
#include <array>
#include <cstdint>
#include <fstream>
#include <immintrin.h>
#include <stdexcept>
namespace junction {
using U64 = uint64_t;
constexpr unsigned NC=29400, NM=20;
constexpr int axis[NM]={1,1,1,0,2,2,2,1,1,1,0,2,2,2,1,0,2,1,0,2};
constexpr int family[NM]={0,0,0,1,2,2,2,3,3,3,4,5,5,5,6,7,8,9,10,11};
constexpr U64 lanes=0x0f0f0f0f0f0f0f0full, edgeId=0xba9876543210ull;
constexpr U64 keyMask=(1ull<<55)-1, root=edgeId<<15;
struct Moves { __m128i a,b; uint16_t center[NC]; };
inline std::array<Moves,NM> moves;
inline void check(bool ok,const char* message){if(!ok)throw std::runtime_error(message);}
inline void load(const char* file){
    std::ifstream in(file,std::ios::binary);
    for(auto& m:moves){
        uint8_t a[16]{},b[16]{};
        in.read(reinterpret_cast<char*>(a),12); in.read(reinterpret_cast<char*>(b),12);
        m.a=_mm_loadu_si128(reinterpret_cast<const __m128i*>(a));
        m.b=_mm_loadu_si128(reinterpret_cast<const __m128i*>(b));
        in.read(reinterpret_cast<char*>(m.center),NC*sizeof(uint16_t));
    }
    check(bool(in) && in.peek()==EOF,"move table size");
}
inline __m128i unpack(U64 state){
    U64 edge=state>>15;
    return _mm_set_epi64x(_pdep_u64(edge>>32,lanes),_pdep_u64(edge,lanes));
}
inline U64 step(__m128i p,unsigned c,unsigned m){
    __m128i v=_mm_shuffle_epi8(moves[m].b,_mm_shuffle_epi8(p,moves[m].a));
    U64 lo=_pext_u64(_mm_cvtsi128_si64(v),lanes);
    U64 hi=_pext_u64(_mm_extract_epi64(v,1),0x0f0f0f0full);
    return (((hi<<32)|lo)<<15)|moves[m].center[c];
}
inline U64 hash64(U64 key){
    key^=key>>30; key*=0xbf58476d1ce4e5b9ull; key^=key>>27; key*=0x94d049bb133111ebull;
    return key^(key>>31);
}
} // namespace junction
