// Full OBTM return cuts for fixed centre projections. The second half
// uses exact centre distances to discard impossible branches.
#include "return_geometry.hpp"
#include <fstream>
#include <iostream>
#include <map>
#include <unordered_map>
#include <unordered_set>

using namespace returnsearch;
namespace {
struct Search : Geometry {
    std::unordered_map<Centre,unsigned> distance;
    std::vector<std::unordered_map<Mask,unsigned char>> cost;
    Search(std::istream& in, unsigned n, const char* file, int selected) : Geometry(in,n,file,selected),cost(endpoints.size()) {}
    void build_pruner() {
        std::vector<Centre> layer;
        for (const auto& [x, i] : endpoints) { distance.emplace(x,0); layer.push_back(x); }
        for (unsigned d = 1; d <= (limit+1)/2; ++d) {
            std::vector<Centre> next;
            for (Centre x : layer) for (int m = 0; m < 36; ++m) {
                Centre z = advance(x,m);
                if (distance.emplace(z,d).second) next.push_back(z);
            }
            layer.swap(next);
        }
    }
    void enumerate() {
        std::unordered_set<Joint,Hash> layer, seen;
        for (auto [x,h] : roots) layer.insert({x,h});
        for (unsigned d=0; d<=limit; ++d) {
            std::unordered_set<Joint,Hash> next;
            for (auto [x,h] : layer) {
                auto it=endpoints.find(x);
                if (it!=endpoints.end()) cost[it->second].emplace(h,static_cast<unsigned char>(d));
                if (d==limit) continue;
                const unsigned remaining = limit-d-1;
                for (int m=0;m<36;++m) {
                    Centre z=advance(x,m);
                    if (remaining<=(limit+1)/2) {
                        auto witness=distance.find(z);
                        if(witness==distance.end() || witness->second>remaining) continue;
                    }
                    Joint v{z,half(wings[m](h),full)};
                    if(!seen.contains(v) && !layer.contains(v)) next.insert(v);
                }
            }
            if(d<limit) { seen.merge(layer); layer.swap(next); }
        }
    }

};
}
int main(int argc, char** argv) { try {
    check(argc == 4 || argc == 6,"args: geometry max-depth output [sphere-file shell]");
    int limit = std::stoi(argv[2]); check(limit >= 0 && limit <= max_depth, "depth range");
    std::ifstream in(argv[1]); Search search(in,limit,argc==6?argv[4]:nullptr,argc==6?std::stoi(argv[5]):0);
    search.build_pruner(); search.enumerate();
    std::ofstream out(argv[3]); check(bool(out), "open cut output");
    for (unsigned i=0;i<search.cost.size();++i) {
        std::vector<unsigned> levels(limit+1);
        std::vector<std::pair<Mask,unsigned char>> sorted(search.cost[i].begin(),search.cost[i].end());
        std::sort(sorted.begin(),sorted.end());
        for(auto [h,d]:sorted){ ++levels[d]; out<<i<<' '<<h<<' '<<unsigned(d)<<'\n'; }
        std::cout<<i; for(unsigned n:levels)std::cout<<' '<<n; std::cout<<'\n';
    }
    out.close(); check(bool(out), "write cuts");
} catch(const std::exception& e) { std::cerr << e.what() << '\n'; return 1; } }
