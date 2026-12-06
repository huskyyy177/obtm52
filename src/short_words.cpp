// A small radius-7 target ball, not a copy of the full enhanced distance table.
#include "geometry.hpp"
#include <filesystem>
#include <fstream>
#include <iostream>
#include <memory>
#include <sstream>
#include <unordered_set>

using namespace cube;
namespace {
struct State { Mask a,r; int p; }; // r = B | C; B outside A, C inside A
U64 pack(State x) { return (U64(x.a)<<25) | (U64(x.r)<<1) | x.p; }
State unpack(U64 k) { return {Mask(k>>25),Mask(k>>1)&full,int(k&1)}; }
Mask normalize(Mask a, Mask r) { return half(r&a,a) | half(r&~a,full^a); }

struct Canon {
    std::vector<Lut> sym, moves;
    std::vector<unsigned char> to_rep = std::vector<unsigned char>(1<<24,255);
    std::vector<std::uint16_t> block = std::vector<std::uint16_t>(1<<24);
    std::vector<Mask> reps;
    std::vector<std::vector<int>> stabs;

    Canon() {
        auto g=spatial_group();
        for (auto& p:g) sym.emplace_back(p);
        std::vector<int> inv;
        for (auto& p:g) {
            Perm q{};
            for (int i=0;i<24;++i) q[p[i]]=i;
            inv.push_back(static_cast<int>(std::find(g.begin(),g.end(),q)-g.begin()));
            check(inv.back()<48,"missing inverse symmetry");
        }
        for (Mask a:combinations(24,8)) {
            if (to_rep[a]!=255) continue;
            stabs.emplace_back();
            for (int s=0;s<48;++s) {
                Mask v=sym[s](a);
                block[v]=static_cast<std::uint16_t>(reps.size());
                to_rep[v]=static_cast<unsigned char>(inv[s]);
                if (v==a && s!=0) stabs.back().push_back(s);
            }
            reps.push_back(a);
        }
        check(reps.size()==15582,"A orbit count");
        for (int m=0;m<36;++m) moves.emplace_back(center_move(m));
    }
    U64 key(State x) const {
        int o=block[x.a]; Mask a=reps[o];
        Mask r=normalize(a,sym[to_rep[x.a]](x.r)), best=r;
        for (int s:stabs[o]) best=std::min(best,normalize(a,sym[s](r)));
        return pack({a,best,x.p});
    }
    State step(State x,int m) const {
        return {moves[m](x.a),moves[m](x.r),x.p ^ int(m>=18 && m%3!=1)};
    }
};

// Store distance+1 in the high bits; zero entries are unused. The keys
// themselves (not just their hashes) are checked on all lookups.
struct Ball {
    static constexpr size_t capacity=1<<24;
    static constexpr U64 keys=(1ull<<49)-1;
    std::vector<U64> entries = std::vector<U64>(capacity);
    static size_t start(U64 k) {
        k^=k>>30; k*=0xbf58476d1ce4e5b9ull; k^=k>>27;
        k*=0x94d049bb133111ebull; return (k^(k>>31))&(capacity-1);
    }
    size_t locate(U64 k) const {
        size_t i=start(k);
        while (entries[i] && (entries[i]&keys)!=k) i=(i+1)&(capacity-1);
        return i;
    }
    bool add(U64 k,int d) {
        size_t i=locate(k);
        if (entries[i]) return false;
        entries[i]=k|(U64(d+1)<<49); return true;
    }
    int get(U64 k) const { return int(entries[locate(k)]>>49)-1; }
    explicit Ball(const Canon& canon) {
        std::vector<U64> front;
        auto splits=combinations(7,4);
        for (int i=0;i<3;++i) {
            Mask a=255u<<(8*i), b=i==0 ? 0xff00u : 255u;
            for (int t:{0,9,14,23,27,28}) {
                U64 k=canon.key({a,b|deposit(splits[t],a),0});
                if (add(k,0)) front.push_back(k);
            }
        }
        constexpr size_t sizes[]{4,9,41,406,4421,54523,712560,9349475};
        check(front.size()==sizes[0],"target orbits");
        for (int d=1;d<=7;++d) {
            std::vector<U64> next;
            if (d<7) next.reserve(sizes[d]);
            size_t count=0;
            for (auto k:front) for (int m=0;m<36;++m) {
                U64 child=canon.key(canon.step(unpack(k),m));
                if (add(child,d)) {++count; if (d<7) next.push_back(child);}
            }
            check(count==sizes[d],"radius-7 layer disagrees with public distribution");
            front.swap(next);
        }
    }
};

struct Fiber { std::array<Mask,3> axes, colors; int p; };
Fiber read_fiber(const std::filesystem::path& path, size_t index, int only, int split) {
    std::ifstream in(path); std::string line;
    check(bool(std::getline(in,line)) && line=="A\tB\tD\tparity\tsplits_A\tsplits_B\tsplits_D", "bad fiber header");
    for (size_t i=0;i<=index;++i) check(bool(std::getline(in,line)),"missing fiber");
    Fiber f{}; std::array<U64,3> ids{}; std::string extra; std::istringstream s(line);
    check(bool(s>>f.axes[0]>>f.axes[1]>>f.axes[2]>>f.p>>ids[0]>>ids[1]>>ids[2]) && !(s>>extra),"invalid fiber");
    check((f.axes[0]|f.axes[1]|f.axes[2])==full && (f.p==0 || f.p==1),"invalid fiber partition/parity");
    auto splits=combinations(7,4);
    for (int i=0;i<3;++i) {
        check(std::popcount(f.axes[i])==8 && ids[i]>0 && !(ids[i]>>35),"invalid axis/split index");
        int rank=(only==i && split>=0) ? split : std::countr_zero(ids[i]);
        check(rank<35 && (ids[i]&(1ull<<rank)),"requested split is not in this L12 fiber");
        f.colors[i]=deposit(splits.at(rank),f.axes[i]);
    }
    return f;
}

struct Search {
    const Canon& c; const Ball& b;
    std::ostream& out;
    int axis=0, cap=0, emitted=0;
    std::array<int,12> word{};

    // At depth four, the depth-7 ball decides membership in the radius-11
    // ball. Earlier hits are also accepted, so padding short words is unneeded.
    bool within11(State x,int depth) const {
        int d=b.get(c.key(x));
        if (d>=0 && depth+d<=11) return true;
        if (depth==4) return false;
        for (int m=0;m<36;++m) if (within11(c.step(x,m),depth+1)) return true;
        return false;
    }

    // Constructive only. Same-family repeats and unsorted commuting adjacent
    // turns can be skipped. Use 27 generators up to free rotations; even a
    // truncated search gives valid positive certificates when replayed.
    void words(State x,int depth,int previous) {
        if (emitted>=cap) return;
        if (depth>=5 && b.get(c.key(x))!=12-depth) return;
        if (depth==12) {
            out<<axis;
            for (int m:word) out<<'\t'<<m;
            out<<'\n'; ++emitted; return;
        }
        for (int m=0;m<27 && emitted<cap;++m) {
            int f=m/3;
            if (previous>=0 && f%3==previous%3 && f<=previous) continue;
            word[depth]=m; words(c.step(x,m),depth+1,f);
        }
    }
};
}

int main(int argc,char** argv) {
    try {
        check(argc==5 || argc==7,"usage: short_words JOINT12_TSV ROW CAP OUTPUT_TSV [ONLY_AXIS SPLIT_RANK]");
        int only=argc==7 ? std::stoi(argv[5]) : -1, split=argc==7 ? std::stoi(argv[6]) : -1;
        check(only>=-1 && only<3 && split>=-1 && split<35,"invalid axis/split selector");
        auto f=read_fiber(argv[1],std::stoul(argv[2]),only,split); int cap=std::stoi(argv[3]);
        check(cap>0 && cap<=1000000,"word cap out of range");
        std::ofstream out(argv[4]); check(bool(out),"cannot open words file");
        out<<"axis"; for (int i=1;i<=12;++i) out<<"\tm"<<i; out<<'\n';
        Canon canon; Ball ball(canon); Search search{canon,ball,out};
        for (int i=0;i<3;++i) {
            if (only>=0 && only!=i) continue;
            State x{f.axes[i],f.axes[(i+1)%3]|f.colors[i],f.p};
            check(!search.within11(x,0),"fiber is not at distance >=12 on this axis");
            search.axis=i; search.cap=cap; search.emitted=0; search.words(x,0,-1);
            check(search.emitted>0,"no positive depth-12 word found");
            std::cout<<"axis "<<i<<": no word <=11; emitted "<<search.emitted<<" depth-12 words\n";
        }
        out.close(); check(bool(out),"word write failed");
    } catch (const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
}
