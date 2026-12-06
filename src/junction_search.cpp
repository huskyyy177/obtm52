// Meet-in-the-middle on the joint stage-3 coordinate. No supplied distances.
// x86-64 BMI2/SSSE3 speed up packing; hash collisions compare all 55 key bits.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <fstream>
#include <immintrin.h>
#include <iostream>
#include <limits>
#include <unordered_map>
#include <stdexcept>
#include <sstream>
#include <string>
#include <vector>

#include "junction_geometry.hpp"
using namespace junction;
struct Ball {
    struct Seed { unsigned cost; U64 code; };
    unsigned radius; size_t mask; std::vector<U64> table;
    std::unordered_map<U64,Seed> seeds;
    explicit Ball(unsigned r,const char* seedFile): radius(r),
      mask((1ull<<(r==9?29:r==8?(seedFile?27:26):r==7?23:20))-1),table(mask+1){
        if(seedFile){
            std::ifstream in(seedFile); U64 key,code; unsigned cost;
            while(in>>key>>cost>>code){
                check(cost<=7 && (key&32767)<NC,"invalid seed");
                seeds.emplace(key,Seed{cost,code});
            }
            check(in.eof() && !seeds.empty(),"bad seed file");
        }
        static constexpr unsigned layer[]={1,3,34,356,3568,34223,331445,3279289,32869934,322793264};
        std::vector<U64> current{root}; insert(root,0);
        for(unsigned d=1;d<=radius;++d){
            std::vector<U64> next;
            if(d<radius)next.reserve(layer[d]); // no frontier needed for the outer shell
            unsigned count=0;
            for(U64 state:current){
                auto p=unpack(state);unsigned c=state&32767;
                for(unsigned m=0;m<NM;++m){
                    U64 child=step(p,c,m);
                    if(insert(child,d)){++count;if(d<radius)next.push_back(child);}
                }
            }
            if(seeds.empty())check(count==layer[d],"reverse ball disagrees with published raw layer");
            for(const auto& [key,v]:seeds){
                if(v.cost==d && insert(key,d)){
                    ++count; if(d<radius)next.push_back(key);
                }
            }
            std::cerr<<"layer "<<d<<" "<<count<<'\n';
            current.swap(next);
        }
    }
    bool insert(U64 state,unsigned d){
        U64 key=state&keyMask;size_t i=hash64(key)&mask;
        while(table[i]){if((table[i]&keyMask)==key)return false;i=(i+1)&mask;}
        table[i]=(U64(d+1)<<55)|key;return true;
    }
    int label(U64 state)const{
        U64 key=state&keyMask;size_t i=hash64(key)&mask;
        while(table[i]){if((table[i]&keyMask)==key)return int(table[i]>>55)-1;i=(i+1)&mask;}
        return -1;
    }
    // A smaller auxiliary ball only supplies a lower bound during planted-word search.
    void descend(U64 state,int d,std::vector<int>& out)const{
        while(d){
            auto it=seeds.find(state);
            if(it!=seeds.end() && int(it->second.cost)==d){
                // Additional moves are in 36-move notation, tagged as 20 + index.
                U64 w=it->second.code;
                for(int i=0;i<d;++i){unsigned m=w&63;w>>=6;
                    check(m<36,"seed move");out.push_back(20+int(m)+2-2*int(m%3));}
                return;
            }
            auto p=unpack(state);unsigned c=state&32767; bool found=false;
            for(unsigned m=0;m<NM;++m){
                U64 next=step(p,c,m);
                if(label(next)==d-1){state=next;out.push_back(m);found=true;--d;break;}
            }
            check(found,"ball has no descending edge");
        }
        check(state==root,"bad root");
    }
};
// Optional lookup for pure stage searches. Every reported word is replayed.
std::vector<unsigned char> edgePattern;
inline unsigned edge_rank(U64 state){
    U64 packed=state>>15;unsigned free=4095,rank=0;
    for(unsigned i=0;i<10;++i){unsigned v=(packed>>(4*i))&15;rank=rank*(12-i)+std::popcount(free&((1u<<v)-1));free^=1u<<v;}
    return rank;
}
struct Search {
    const Ball& ball; std::vector<int> word; U64 probes=0;
    bool visit(U64 state,int left,int last){
        if(left<=int(ball.radius)){
            ++probes;int d=ball.label(state);
            if(d<0||d>left)return false;
            ball.descend(state,d,word);return true;
        }
        if(state==root)return true;
        if(!edgePattern.empty() && edgePattern[edge_rank(state)]>left)return false;
        auto p=unpack(state);unsigned c=state&32767;
        for(int m=0;m<int(NM);++m){
            // Same-axis moves commute. Merge repeated families and sort the others.
            if(last>=0 && axis[m]==axis[last] && family[m]<=family[last])continue;
            word.push_back(m);
            if(visit(step(p,c,m),left-1,m))return true;
            word.pop_back();
        }
        return false;
    }
};
// Preserve every distinct history even when two words reach the same projected
// vertex: their actions on the unobserved three-cube can differ.
struct RouteList {
    const Ball& ball;
    unsigned index;
    int alphabet;
    std::vector<int> word;
    void visit(U64 state, int left, int last) {
        if (left <= int(ball.radius)) {
            int d = ball.label(state);
            if (d < 0 || d > left) return;
        }
        if (left == 0) {
            check(state == root, "route endpoint");
            std::cout << index;
            for (int m : word) std::cout << ' ' << m;
            std::cout << '\n';
            return;
        }
        auto p = unpack(state);
        for (int m = 0; m < alphabet; ++m) {
            if (last >= 0 && axis[m] == axis[last] && family[m] <= family[last]) continue;
            word.push_back(m);
            visit(step(p, state & 32767, m), left - 1, m);
            word.pop_back();
        }
    }
};
// Compare full ordinary spheres with the same graph seeded by physically
// certified returns. Stored keys omit two fixed-parity edge images. They
// remain injective on this graph, including when passed back to label().
void compare_shells(const Ball& ordinary, const Ball& weighted) {
    std::array<std::array<U64,10>,10> counts{};
    for (U64 entry : ordinary.table) {
        if (!entry) continue;
        unsigned depth = unsigned(entry >> 55) - 1;
        int alternate = weighted.label(entry & keyMask);
        int cost = alternate < 0 ? int(depth) : std::min(int(depth), alternate);
        ++counts[depth][cost];
    }
    for (unsigned d = 0; d <= ordinary.radius; ++d) {
        for (unsigned c = 0; c <= d; ++c) std::cout << d << ' ' << c << ' ' << counts[d][c] << '\n';
    }
}

void candidate_seeds(const Ball& ordinary, const char* filename, unsigned seedLimit) {
    std::ifstream in(filename);
    U64 key, code;
    unsigned cost;
    while (in >> key >> cost >> code) {
        int d = ordinary.label(key);
        if ((d >= 0 && d <= int(cost)) || (d < 0 && cost > seedLimit)) continue;
        std::vector<int> anchor;
        if (d >= 0) ordinary.descend(key, d, anchor);
        std::cout << key << ' ' << cost << ' ' << code << ' ' << d;
        for (int m : anchor) std::cout << ' ' << m;
        std::cout << '\n';
    }
    check(in.eof(), "invalid candidate seeds");
}
int main(int argc,char** argv){try{
    if (argc == 5) {
        load(argv[1]);
        int radius = std::stoi(argv[2]);
        check(radius >= 6 && radius <= 9, "sphere comparison radius");
        Ball ordinary(radius, nullptr);
        std::string mode = argv[3];
        if (mode == "--seed-candidates") candidate_seeds(ordinary, argv[4], 5);
        else if (mode == "--compare-shells") compare_shells(ordinary, Ball(radius-1, argv[4]));
        else throw std::runtime_error("invalid sphere comparison mode");
        return 0;
    }
    check(argc==3 || argc==4,"args: move-table radius(6..8) [physical-seeds|--routes|--positive-routes]");load(argv[1]);int r=std::stoi(argv[2]);
    check(6<=r&&r<=8,"radius");bool positive = argc == 4 && std::string(argv[3]) == "--positive-routes";
    bool list = positive || (argc == 4 && std::string(argv[3]) == "--routes");
    Ball ball(r,argc == 4 && !list ? argv[3] : nullptr);
    if(argc==3){if(const char* path=std::getenv("CUBE_STAGE_EDGE_PATTERN")){
        std::ifstream in(path,std::ios::binary);edgePattern.resize(239500800);
        check(bool(in.read(reinterpret_cast<char*>(edgePattern.data()),edgePattern.size()))&&in.peek()==EOF&&edgePattern[0]==0,"invalid edge search pattern");}}
    struct Query { U64 p; int c,budget; };
    std::vector<Query> queries;
    Query input{};
    while(std::cin>>input.p>>input.c>>input.budget)queries.push_back(input);
    check(std::cin.eof(),"malformed input");
    for (const auto& [p,c,budget] : queries) {
        check(p<(1ull<<48) && c>=0 && c<int(NC) && budget>=0 && budget<=18,"input range");
        std::array<int,12> perm{};unsigned set=0;int inversions=0;
        for(int i=0;i<12;++i){perm[i]=(p>>(4*i))&15;set|=1u<<perm[i];
            for(int j=0;j<i;++j)inversions+=perm[j]>perm[i];}
        check(set==4095 && !(inversions&1),"even edge permutation required");
    }
    if (list) {
        for (unsigned i = 0; i < queries.size(); ++i) {
            const auto& q = queries[i];
            check(q.budget <= 16, "route query depth");
            RouteList routes{ball, i, positive ? 17 : int(NM), {}};
            routes.visit((q.p << 15) | q.c, q.budget, -1);
        }
        return 0;
    }
    std::vector<std::string> output(queries.size());
    #pragma omp parallel for schedule(dynamic,1)
    for(size_t index=0;index<queries.size();++index){
        auto [p,c,budget]=queries[index];

        U64 start=(p<<15)|c; Search s{ball,{},0}; bool found=s.visit(start,budget,-1);
        if(found){
            U64 state=start; bool physical=false;
            for(int m:s.word){
                if(m>=20){physical=true;break;}
                state=step(unpack(state),state&32767,m);
            }
            check((physical || state==root) && int(s.word.size())<=budget,"solution replay");
        }
        std::ostringstream line;
        line<<(found?"HIT":"MISS")<<' '<<s.probes;
        for(int m:s.word)line<<' '<<m;
        output[index]=line.str();
    }
    for(const auto& line:output)std::cout<<line<<'\n';
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
