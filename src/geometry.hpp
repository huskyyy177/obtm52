#pragma once
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cstdlib>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

namespace cube {
using Mask = std::uint32_t;
using U64 = std::uint64_t;
using Vec = std::array<int, 3>;
using Perm = std::array<int, 24>;  // old position -> new position
constexpr Mask full = (1u << 24) - 1;

inline void check(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}

// Observer looks at F (+z); U is +y and R is +x. Face rings in TPR order.
constexpr std::array<Vec,24> centers{{
    {-1,3,-1},{1,3,-1},{1,3,1},{-1,3,1}, {-1,-3,1},{1,-3,1},{1,-3,-1},{-1,-3,-1},
    {-1,1,3},{1,1,3},{1,-1,3},{-1,-1,3}, {1,1,-3},{-1,1,-3},{-1,-1,-3},{1,-1,-3},
    {3,1,1},{3,1,-1},{3,-1,-1},{3,-1,1}, {-3,1,-1},{-3,1,1},{-3,-1,1},{-3,-1,-1}
}};

inline std::vector<Perm> spatial_group() {
    std::vector<Perm> out;
    Vec axes{0,1,2};
    do {
        for (int signs = 0; signs < 8; ++signs) {
            Perm p{};
            for (int i = 0; i < 24; ++i) {
                Vec v{};
                for (int j = 0; j < 3; ++j)
                    v[j] = centers[i][axes[j]] * ((signs >> j & 1) ? -1 : 1);
                auto it = std::find(centers.begin(), centers.end(), v);
                check(it != centers.end(), "invalid signed spatial symmetry");
                p[i] = static_cast<int>(it - centers.begin());
            }
            out.push_back(p);
        }
    } while (std::next_permutation(axes.begin(), axes.end()));
    check(std::set<Perm>(out.begin(),out.end()).size() == 48, "symmetry group size");
    return out;
}

inline Mask image(Mask x, const Perm& p) {
    Mask y = 0;
    for (; x; x &= x - 1) y |= 1u << p[std::countr_zero(x)];
    return y;
}
inline Mask deposit(Mask local, Mask container) {
    Mask y = 0;
    for (; local; local >>= 1, container &= container - 1)
        if (local & 1) y |= container & -container;
    return y;
}
inline Mask extract(Mask x, Mask container) {
    Mask y = 0, bit = 1;
    for (; container; container &= container - 1, bit <<= 1)
        if (x & (container & -container)) y |= bit;
    return y;
}
inline Mask half(Mask x, Mask container) { return std::min(x, container ^ x); }

inline Perm center_move(int move) {
    constexpr int axes[]{1,0,2,1,0,2}; // URFDLB
    int face=(move/3)%6, axis=axes[face], sign=face<3 ? 1 : -1;
    int u=(axis+1)%3, v=(axis+2)%3;
    Perm p{};
    for (int i=0;i<24;++i) {
        Vec x=centers[i];
        if (x[axis]*sign >= (move>=18 ? 1 : 3)) {
            for (int k=0;k<=move%3;++k) {
                int old=x[u]; x[u]=sign*x[v]; x[v]=-sign*old;
            }
        }
        auto it=std::find(centers.begin(),centers.end(),x);
        check(it!=centers.end(), "invalid center move");
        p[i]=static_cast<int>(it-centers.begin());
    }
    return p;
}

struct Lut {
    std::array<std::array<Mask,256>,3> chunk{};
    explicit Lut(const Perm& p) {
        for (int i=0;i<3;++i) for (unsigned j=1;j<256;++j)
            chunk[i][j]=chunk[i][j&(j-1)] | (1u<<p[8*i+std::countr_zero(j)]);
    }
    Mask operator()(Mask x) const {
        return chunk[0][x&255] | chunk[1][x>>8&255] | chunk[2][x>>16];
    }
};

// Equal-weight binary masks in colex order; omit the largest position to
// represent an unordered half of a balanced split.
inline std::vector<Mask> combinations(int n, int k) {
    std::vector<Mask> out;
    for (Mask m = (1u << k) - 1; m < (1u << n);) {
        out.push_back(m);
        Mask low = m & -m, next = m + low;
        m = next | (((next ^ m) / low) >> 2);
    }
    return out;
}
} // namespace cube
