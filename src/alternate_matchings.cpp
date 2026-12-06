// Test every remaining matching of a centre shell against both other colour axes.
// Each alternative has its own independent 4+4 split. Positive hits carry an
// actual forward/backward physical word. Missing entries are conservative.
#include "return_meet.hpp"
#include "wing_matching.hpp"
#include <atomic>
#include <filesystem>
#include <mutex>
#include <thread>
#include <iostream>
using namespace returnsearch;
using wingmatching::Mate;
struct Case {unsigned id;Mask a,b,c;unsigned p;std::vector<U64> ranks;};
using CutIndex=std::unordered_map<Mask,std::vector<unsigned>>;
CutIndex index_ranks(const Case& x) {
    CutIndex index;
    for(unsigned i=0;i<x.ranks.size();++i){
        auto mate=wingmatching::unrank(x.ranks[i]);std::array<unsigned,24> order{};
        std::array<Mask,12> pairs{};Mask h=0;unsigned j=0;
        for(unsigned u=0;u<24;++u)if(u<mate[u]){unsigned v=mate[u];
            order[j]=u;order[j+12]=v;h|=1u<<u;pairs[j++]=(1u<<u)|(1u<<v);}
        if(wingmatching::sign(order)!=int(x.p))h^=pairs[10];
        for(unsigned t=0;t<1024;++t){if(t)h^=pairs[std::countr_zero(t)]^pairs[10];index[half(h,full)].push_back(i);}
    }
    return index;
}
struct Query {
    const Meet& ball;const CutIndex& index;std::vector<bool> missed;unsigned left;
    std::vector<unsigned char> seen=std::vector<unsigned char>(1u<<23);std::vector<Mask> touched;
    explicit Query(const Meet& b,const CutIndex& c):ball(b),index(c),left(0){}
    void reset(unsigned n){for(auto h:touched)seen[h]=0;touched.clear();missed.assign(n,true);left=n;}
    void consume(Mask h){h=half(h,full);if(seen[h])return;seen[h]=1;touched.push_back(h);
        auto it=index.find(h);if(it!=index.end())for(unsigned j:it->second)if(missed[j]){missed[j]=false;--left;}}
    void visit(Centre x,const Perm& back,unsigned depth,int prev){
        auto it=ball.middle.find(x);
        if(it!=ball.middle.end()){
            Lut lut(back);for(const auto& [h,w]:it->second)if(w+depth<=ball.limit){consume(lut(h));if(!left)return;}
        }
        if(depth+ball.back==ball.limit)return;
        for(int m=0;m<36&&left;++m){int f=m/3;if(prev>=0&&f%3==prev%3&&f<=prev)continue;
            auto y=ball.advance(x,m);unsigned rest=ball.limit-ball.back-depth-1;
            if(rest<=2){auto next=ball.nearMiddle.find(y);if(next==ball.nearMiddle.end()||next->second>rest)continue;}
            Perm back2;for(int j=0;j<24;++j)back2[j]=back[ball.pulls[m][j]];
            visit(y,back2,depth+1,f);
        }
    }
};
int main(int argc,char**argv){try{
    check(argc==6,"args: geometry cases budget workers output");unsigned budget=std::stoul(argv[3]),workers=std::stoul(argv[4]);
    check(budget>=6&&budget<=10&&workers>=1&&workers<=32,"range");std::ifstream geom(argv[1]),cases(argv[2]);Meet ball(geom,budget,nullptr,0);ball.build_near(2);
    std::vector<Case> jobs;Case x{};unsigned n;
    while(cases>>x.id>>x.a>>x.b>>x.c>>x.p>>n){check(n>0&&n<=3000&&x.p<2,"case size");x.ranks.resize(n);for(auto& r:x.ranks)cases>>r;check(bool(cases),"missing rank");jobs.push_back(x);}
    check(cases.eof()&&!jobs.empty(),"cases");std::atomic<size_t> cursor=0;std::vector<std::thread> pool;std::mutex writing;std::ofstream out(argv[5]);check(bool(out),"output");
    for(unsigned w=0;w<workers;++w)pool.emplace_back([&]{
        Perm identity;for(int i=0;i<24;++i)identity[i]=i;
        for(;;){auto k=cursor.fetch_add(1);if(k>=jobs.size())break;const Case& task=jobs[k];auto index=index_ranks(task);Query query(ball,index);
            std::vector<std::array<U64,2>> failed(task.ranks.size());
            for(int ax=0;ax<2;++ax){Mask a=ax?full^task.a^task.b:task.b;unsigned split=0;
                for(Mask local:combinations(7,4)){Mask c=deposit(local,a),b=half(task.a,full^a);query.reset(unsigned(task.ranks.size()));
                    query.visit(pack(a,b|c,task.p),identity,0,-1);for(unsigned i=0;i<task.ranks.size();++i)if(query.missed[i])failed[i][ax]|=1ull<<split;
                    ++split;}}
            std::lock_guard lock(writing);out<<task.id<<' '<<task.ranks.size();for(auto y:failed)out<<' '<<y[0]<<' '<<y[1];out<<std::endl;
        }});
    for(auto& t:pool)t.join();
    check(bool(out),"writing result");
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
