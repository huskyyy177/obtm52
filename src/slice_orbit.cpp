// Exact orbit in the product of two finite permutation actions. The input
// supplies separate Schreier transition tables, each rooted at index zero.
// Shared move IDs are crucial: the two conjugated supports are correlated.
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>
using Table = std::vector<std::array<uint16_t,18>>;
Table read_table(unsigned n) {
    if (!n || n > 65535) throw std::runtime_error("component range");
    Table table(n);
    for (auto& row : table) for (auto& cell : row) {
        unsigned v;
        if (!(std::cin >> v) || v >= n) throw std::runtime_error("invalid component transition");
        cell = static_cast<uint16_t>(v);
    }
    for (unsigned j = 0; j < n; ++j) for (int m = 0; m < 18; ++m)
        if (table[table[j][m]][(m/3)*3+2-m%3] != j) throw std::runtime_error("noninvertible action");
    return table;
}
int main() { try {
    std::ios::sync_with_stdio(false);
    unsigned nc, nw, k;
    if (!(std::cin >> nc >> nw)) throw std::runtime_error("missing dimensions");
    auto centers=read_table(nc), wings=read_table(nw);
    uint32_t size=nc*nw;
    std::vector<int8_t> parent_move(size,-1);
    std::vector<uint32_t> queue{0}; queue.reserve(size);parent_move[0]=18;
    size_t lo=0;
    for (int depth=0;lo<queue.size();++depth) {
        size_t hi=queue.size();std::cout<<"L "<<depth<<' '<<(hi-lo)<<'\n';
        for (size_t i=lo;i<hi;++i) {
            uint32_t s=queue[i];auto const& c=centers[s/nw];auto const& w=wings[s%nw];
            for (int m=0;m<18;++m) {
                uint32_t t=uint32_t(c[m])*nw+w[m];
                if (parent_move[t]<0) {parent_move[t]=static_cast<int8_t>(m);queue.push_back(t);}
            }
        }
        lo=hi;
    }
    if (!(std::cin >> k)) throw std::runtime_error("missing probes");
    for (unsigned i=0;i<k;++i) {
        uint32_t s;
        if (!(std::cin >> s) || s>=size) throw std::runtime_error("invalid probe");
        std::cout<<"P "<<s;
        if (parent_move[s]<0) {std::cout<<" -1\n";continue;}
        std::vector<int> reverse;
        while (s) {
            int m=parent_move[s], back=m/3*3+2-m%3; reverse.push_back(m);
            s=uint32_t(centers[s/nw][back])*nw+wings[s%nw][back];
        }
        for(auto it=reverse.rbegin();it!=reverse.rend();++it) std::cout<<' '<<*it;
        std::cout<<'\n';
    }
} catch(const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;} }
