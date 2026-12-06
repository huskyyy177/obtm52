#pragma once
#include "return_geometry.hpp"
namespace returnsearch {
struct Meet : Geometry {
    std::unordered_map<Centre,std::vector<std::pair<Mask,unsigned>>> middle;
    std::vector<Perm> pulls;
    // Distances to the centre projection of the backward ball. An outer
    // node with at most two turns left need only expand a child in this map.
    std::unordered_map<Centre,unsigned char> nearMiddle;

    std::vector<unsigned char> costs=std::vector<unsigned char>(1u<<23,255);
    std::vector<Mask> changed;
    unsigned back;
    const std::unordered_map<Centre,std::vector<std::pair<Mask,unsigned>>>* ballView=nullptr;
    const std::unordered_map<Centre,unsigned char>* nearView=nullptr;
    Meet(std::istream& in,unsigned n,const char* file,int shell):Geometry(in,n,file,shell),back(std::min(4u,n/2)){
        for(const auto& action:wings){Perm r{};for(int i=0;i<24;++i)r[std::countr_zero(action(1u<<i))]=i;pulls.push_back(r);}
        std::unordered_set<Joint,Hash> layer,seen;
        for(auto [x,h]:roots)layer.insert({x,h});
        for(unsigned d=0;d<=back;++d){
            std::unordered_set<Joint,Hash> next;
            for(auto [x,h]:layer){
                middle[x].emplace_back(h,d);
                if(d==back)continue;
                for(int m=0;m<36;++m){Joint z{advance(x,m),half(wings[m](h),full)};
                    if(!seen.contains(z) && !layer.contains(z))next.insert(z);}
            }
            seen.merge(layer);layer.swap(next);
        }
    }
    void build_near(unsigned radius){
        std::vector<Centre> layer;for(const auto& [x,v]:middle){nearMiddle.emplace(x,0);layer.push_back(x);}
        for(unsigned d=1;d<=radius;++d){std::vector<Centre> next;
            for(Centre x:layer)for(int m=0;m<36;++m){Centre z=advance(x,m);if(nearMiddle.emplace(z,d).second)next.push_back(z);}
            layer.swap(next);
        }
    }
    void collect(Centre x,const Perm& pull,unsigned d){
        const auto& cached=ballView?*ballView:middle;auto it=cached.find(x); if(it==cached.end())return;
        // For sparse centre buckets direct bit transport is cheaper than a 3x256 LUT.
        auto save=[&](Mask h,unsigned w){h=half(h,full);auto& best=costs[h];
            if(best==255)changed.push_back(h);
            best=std::min(best,static_cast<unsigned char>(w+d));};
        if(it->second.size()<50){for(auto [h,w]:it->second)save(image(h,pull),w);}
        else{Lut table(pull);for(auto [h,w]:it->second)save(table(h),w);}
    }
    void visit(Centre x,const Perm& pull,unsigned d,int prev){
        // Every shorter path can be split with a forward part of length 0,
        // or a terminal word of length exactly back. Recording every valid
        // split still gives the minimum with no assumption on its geodesic.
        collect(x,pull,d); if(d==limit-back)return;
        for(int m=0;m<36;++m){
            int f=m/3;
            // Adjacent turns in one family compose to a single allowed turn.
            // Distinct coaxial families commute, so sort maximal coaxial runs.
            if(prev>=0 && (f%3==prev%3 && f<=prev))continue;
            Centre z=advance(x,m);unsigned remaining=limit-back-d-1;
            const auto& cached=ballView?*ballView:middle;
            const auto& near=nearView?*nearView:nearMiddle;
            if(remaining==0 && !cached.contains(z))continue;
            if(remaining==1 && !near.empty()) {auto it=near.find(z);if(it==near.end()||it->second>remaining)continue;}
            Perm next{};for(int i=0;i<24;++i)next[i]=pull[pulls[m][i]];
            visit(z,next,d+1,f);
        }
    }
    bool witness(Centre x, Mask h, unsigned d, int prev, std::ostream& out, std::vector<int>& word) {
        auto it=middle.find(x);
        if(it!=middle.end())for(auto [v,steps]:it->second)if(v==h){
            for(int m:word)out<<m<<' ';
            while(steps){bool descended=false;
                for(int m=0;m<36 && !descended;++m){Centre z=advance(x,m);Mask nh=half(wings[m](h),full);
                    auto next=middle.find(z);if(next==middle.end())continue;
                    for(auto [nh2,rem]:next->second)if(nh==nh2 && rem+1==steps){out<<m<<' ';x=z;h=nh;--steps;descended=true;break;}}
                check(descended,"missing backward witness predecessor");
            }
            out<<'\n';return true;
        }
        if(d==limit-back)return false;
        for(int m=0;m<36;++m){int f=m/3;if(prev>=0 && f%3==prev%3 && f<=prev)continue;
            Centre z=advance(x,m);unsigned rem=limit-back-d-1;
            if(rem<=1){auto near=nearMiddle.find(z);if(near==nearMiddle.end() || near->second>rem)continue;}
            word.push_back(m);
            if(witness(z,half(wings[m](h),full),d+1,f,out,word))return true;
            word.pop_back();
        }
        return false;
    }

};
}
