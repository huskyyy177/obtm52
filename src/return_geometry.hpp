#pragma once
#include "geometry.hpp"
#include <fstream>
#include <map>
#include <unordered_map>
#include <unordered_set>
namespace returnsearch {
using namespace cube;
using Centre = std::uint64_t;
constexpr Mask rl = 0xff0000, ud = 255;
constexpr int max_depth = 9;

inline Centre pack(Mask a, Mask bc, unsigned sign) {
    return (Centre(a) << 25) | (Centre(bc) << 1) | sign;
}
struct Geometry {
    std::vector<Lut> centres, wings;
    std::vector<unsigned> signs;
    std::vector<std::pair<Centre, Mask>> roots;
    std::map<Centre, unsigned> endpoints;
    unsigned limit;
    Geometry(std::istream& in, unsigned depth, const char* sphere, int selected) : limit(depth) {
        for (int m = 0; m < 36; ++m) {
            Perm c{}, w{}; unsigned sign;
            for (auto& v : c) in >> v;
            for (auto& v : w) in >> v;
            in >> sign;
            check(in && c == center_move(m) && sign <= 1, "invalid generator");
            centres.emplace_back(c); wings.emplace_back(w); signs.push_back(sign);
        }
        for (unsigned i = 0; i < 6; ++i) {
            Mask c; in >> c; endpoints.emplace(pack(rl, ud | c, 0), i);

        }
        Mask a, b, c, h; unsigned p;
        while (in >> a >> b >> c >> p >> h) {
            check(std::popcount(h) == 12 && half(h, full) == h && p == 0, "invalid target");
            roots.emplace_back(pack(a,b|c,p),h);
        }
        check(in.eof() && roots.size() == 18 && endpoints.size() == 6, "target count");
        if (sphere) {
            endpoints.clear(); std::ifstream input(sphere); int d;
            while (input >> d >> a >> b >> c >> p) if (d == selected) {
                unsigned id = unsigned(endpoints.size());
                check(endpoints.emplace(pack(a,b|c,p),id).second,"duplicate shell input");
            }
            check(input.eof() && !endpoints.empty(),"missing shell endpoints");
        }
    }
    Centre advance(Centre x, int m) const {
        Mask a = centres[m](Mask(x >> 25));
        Mask bc = centres[m](Mask(x >> 1) & full);
        return pack(a, half(bc & a, a) | half(bc & ~a, full ^ a), (x & 1) ^ signs[m]);
    }
};
    struct Joint {
        Centre centre;
        Mask cut;
        bool operator==(const Joint&) const = default;
    };
    struct Hash {
        size_t operator()(const Joint& v) const {
            U64 k = v.centre ^ (U64(v.cut)*0x9e3779b97f4a7c15ull);
            k ^= k>>30; k *= 0xbf58476d1ce4e5b9ull; return k^(k>>31);
        }
    };
}
