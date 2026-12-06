#pragma once
#include "geometry.hpp"

namespace phase1 {
using namespace cube;
constexpr int nb=6435, nc=35, pairs=nb*nc;
struct Codec {
    std::vector<Perm> group = spatial_group();
    std::vector<Mask> bs = combinations(15,8), cs = combinations(7,4);
    std::array<int,32768> br{};
    std::array<int,128> cr{};

    Codec() {
        br.fill(-1); cr.fill(-1);
        for (int i=0; i<nb; ++i) br.at(bs.at(i))=i;
        for (int i=0; i<nc; ++i) cr.at(cs.at(i))=i;
    }

    int split_rank(Mask c, Mask a) const {
        int r = cr.at(extract(half(c,a), a));
        check(r >= 0, "not a 4+4 split");
        return r;
    }

    // Enumerate minimal (B,C) ranks under Stab(A). First reject nonminimal
    // B's, then test C only under Stab(A,B). Parity is spatially invariant.
    std::vector<int> tails(Mask a, const std::vector<int>& stabilizer) const {
        Mask outside = full ^ a;
        std::vector<std::vector<int>> b_act, c_act;
        for (int s : stabilizer) {
            std::vector<int> b, c;
            for (Mask m : bs) {
                Mask v = image(deposit(m,outside),group[s]);
                b.push_back(br.at(extract(half(v,outside),outside)));
            }
            for (Mask m : cs) c.push_back(split_rank(image(deposit(m,a),group[s]),a));
            b_act.push_back(std::move(b)); c_act.push_back(std::move(c));
        }
        std::vector<int> result, fix;
        for (int b=0; b<nb; ++b) {
            fix.clear(); bool minimal=true;
            for (size_t s=0; s<b_act.size(); ++s) {
                int v=b_act[s][b];
                if (v<b) { minimal=false; break; }
                if (v==b) fix.push_back(static_cast<int>(s));
            }
            if (!minimal) continue;
            for (int c=0; c<nc; ++c)
                if (std::none_of(fix.begin(),fix.end(),[&](int s){return c_act[s][c]<c;}))
                    result.push_back(b*nc+c);
        }
        return result;
    }
};

} // namespace phase1
