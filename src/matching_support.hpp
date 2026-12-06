#pragma once
#include "geometry.hpp"

namespace matching_support {
using namespace cube;
inline constexpr size_t legal_per_matching=1024;
struct MatchingSupport {
    std::vector<unsigned char> residual=std::vector<unsigned char>(1<<23);
    std::vector<Mask> pending=combinations(23,12);
    MatchingSupport() { for (Mask h:pending) residual[h]=1; }
    // Necessary condition for H to belong to an entirely missed matching.
    // Pick x in H. Its mate y is outside. For EVERY other x' in H there
    // must be a y' outside, distinct from y, for which swapping both pairs
    // gives another residual cut of THE SAME physical sign.
    bool can_survive(Mask h) const {
        Mask x=h&-h, outside=full^h;
        for (Mask ys=outside;ys;ys&=ys-1) {
            Mask y=ys&-ys; bool possible=true;
            for (Mask xs=h^x;xs;xs&=xs-1) {
                Mask base=h^x^y^(xs&-xs); bool found=false;
                for (Mask zs=outside^y;zs;zs&=zs-1) {
                    if (residual[half(base^(zs&-zs),full)]) {found=true;break;}
                }
                if (!found) {possible=false;break;}
            }
            if (possible) return true;
        }
        return false;
    }

    // Stronger necessary test: provisionally assign several mates, requiring
    // every pair of assigned mates to pass the same even-two-switch test.
    // Unassigned rows carry domains, so a failed assignment prunes its branch.
    bool support(Mask h, const std::array<Mask,12>& xs, unsigned rows,
                 const std::array<Mask,12>& dom, int left) const {
        if (!left || !rows) return true;
        int pick=-1, best=25;
        for (auto r=rows;r;r&=r-1) {
            int i=std::countr_zero(r), n=std::popcount(dom[i]);
            if (n<best) {best=n;pick=i;}
        }
        rows ^= 1u<<pick;
        for (Mask ys=dom[pick];ys;ys&=ys-1) {
            Mask y=ys&-ys; auto next=dom; bool valid=true;
            for (auto r=rows;r;r&=r-1) {
                int j=std::countr_zero(r); Mask ok=0, base=h^xs[pick]^xs[j]^y;
                for (Mask zs=dom[j]&~y;zs;zs&=zs-1) {
                    Mask z=zs&-zs;
                    if (residual[half(base^z,full)]) ok|=z;
                }
                if (!ok) {valid=false;break;}
                next[j]=ok;
            }
            if (valid && support(h,xs,rows,next,left-1)) return true;
        }
        return false;
    }
    bool can_survive_deep(Mask h, int depth) const {
        std::array<Mask,12> xs{},dom{}; int i=0;
        for (Mask v=h;v;v&=v-1) xs[i++]=v&-v;
        dom.fill(full^h);
        return support(h,xs,4095,dom,depth);
    }

    std::vector<size_t> certify(int depth) {
        std::vector<size_t> rounds{pending.size()};
        while (pending.size()>=legal_per_matching) {
            std::vector<Mask> kept;
            for (Mask h:pending)
                if (depth==1 ? can_survive(h) : can_survive_deep(h,depth)) kept.push_back(h);
            if (kept.size()==pending.size()) break;
            for (Mask h:pending) residual[h]=0;
            for (Mask h:kept) residual[h]=1;
            pending.swap(kept); rounds.push_back(pending.size());
        }
        return rounds;
    }
};
}
