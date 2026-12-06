// All cost-minimal candidate words up to the supplied radius from R*Uw2.
// First search centre colours alone: with <=2 plies left, prune only by an
// exact multi-source centre ball. Inspect the 96 symbolic stickers at hits.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

using Byte = std::uint8_t;
template<size_t N> using A = std::array<Byte,N>;
using S=A<96>; using C=A<24>; using H=A<54>;
template<size_t N> A<N> read_vec(int limit) {
    A<N> a{};
    for (auto& i:a) {int t=-1; if (!(std::cin>>t) || t<0 || t>=limit) throw std::runtime_error("invalid table"); i=Byte(t);}
    return a;
}
template<size_t N> A<N> act(const A<N>& x, const A<N>& p) {
    A<N> y; for(size_t j=0;j<N;++j)y[j]=x[p[j]]; return y;
}
template<size_t N> void is_perm(A<N> a) {
    std::sort(a.begin(),a.end()); for(size_t j=0;j<N;++j)if(a[j]!=j)throw std::runtime_error("not a permutation");
}
struct Hash {
    size_t operator()(const C& c)const noexcept {
        std::uint64_t h=0xcbf29ce484222325ULL; for(auto v:c)h=(h^v)*1099511628211ULL; return h;
    }
};
struct Search {
    int depth; S x0, symbols; std::array<S,36> mv; std::array<C,36> cm;
    A<24> slots; std::array<S,24> frames; std::array<int,54> first;
    std::unordered_map<C,int,Hash> rev;
    std::map<C,int> goal; std::map<H,std::vector<int>> results;
    std::vector<int> path; C start{};
    explicit Search(int d):depth(d) {
        symbols=read_vec<96>(54); slots=read_vec<24>(96);
        first.fill(-1);
        for(int i=0;i<96;++i)first[symbols[i]]=i;
        if(std::find(first.begin(),first.end(),-1)!=first.end())throw std::runtime_error("symbols");
        for(int m=0;m<36;++m){
            mv[m]=read_vec<96>(96); is_perm(mv[m]);
            for(int j=0;j<24;++j){
                auto it=std::find(slots.begin(),slots.end(),mv[m][slots[j]]);
                if(it==slots.end())throw std::runtime_error("centre map");
                cm[m][j]=Byte(it-slots.begin());
            }
        }
        x0=act(symbols,mv[19]); for(int j=0;j<24;++j)start[j]=x0[slots[j]];
        // A table keyed by centre colours returns the rotation UNDOING them.
        std::vector<C> q;
        for(int f=0;f<24;++f){
            frames[f]=read_vec<96>(96); is_perm(frames[f]); S inv{};
            for(int j=0;j<96;++j)inv[frames[f][j]]=Byte(j);
            C g; for(int j=0;j<24;++j)g[j]=symbols[inv[slots[j]]];
            if(!goal.emplace(g,f).second)throw std::runtime_error("duplicate centre frame");
            q.push_back(g); rev.emplace(g,0);
        }
        for(size_t i=0;i<q.size();++i){
            C c=q[i]; int n=rev.at(c); if(n==2)continue;
            for(auto& m:cm){auto y=act(c,m); if(rev.emplace(y,n+1).second)q.push_back(y);}
        }
    }
    void hit(int f) {
        S x=x0; for(int m:path)x=act(x,mv[m]); x=act(x,frames[f]);
        H h; for(int j=0;j<54;++j)h[j]=x[first[j]];
        for(int i=0;i<96;++i)if(x[i]!=h[symbols[i]])return; // split wing
        auto it=results.find(h);
        if(it==results.end() || it->second.size()>path.size())results[h]=path;
    }
    void dfs(const C& c,int left,int last) {
        if(left<=2){auto i=rev.find(c); if(i==rev.end() || i->second>left)return;}
        if(auto i=goal.find(c); i!=goal.end())hit(i->second);
        if(!left)return;
        for(int m=0;m<36;++m) {
            // Block ranks on one axis can be sorted: the layers commute.
            // Repeated ranks then combine in <=1 move. No least length lost.
            if(last>=0 && m/3%3==last/3%3 && m/3<=last/3)continue;
            path.push_back(m); dfs(act(c,cm[m]),left-1,m); path.pop_back();
        }
    }
    void emit(){
        dfs(start,depth,-1);
        for(auto& [h,w]:results){
            for(auto i:h)std::cout<<int(i)<<' ';
            std::cout<<':' ; for(int m:w)std::cout<<' '<<m; std::cout<<'\n';
        }
    }
};
int main(int argc,char** argv) {
    try {if(argc!=2)throw std::runtime_error("expected radius"); int d=std::stoi(argv[1]);
         if(d<0 || d>6)throw std::runtime_error("radius 0..6");
         Search s(d); s.emit();}
    catch(const std::exception& e){std::cerr<<e.what()<<'\n'; return 1;}
}
