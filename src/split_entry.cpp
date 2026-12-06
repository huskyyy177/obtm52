// Positive stage-entry words for fixed centre/wing projections. The prefix
// goes to a canonical centre root. A joint radius-four backward ball supplies
// the seven-turn suffix, checked after transporting each legal cut.
#include "return_meet.hpp"
#include "wing_matching.hpp"
#include <iostream>
#include <thread>
#include <atomic>
#include <mutex>
using namespace returnsearch;
struct Input {unsigned id;Mask a,b,c;unsigned parity;U64 rank;};
using Word=std::vector<unsigned>;
struct Solver {
    const Meet& ball;const std::unordered_map<Centre,int>& home;std::vector<unsigned char> legal=std::vector<unsigned char>(1u<<23);std::vector<Mask> flags;
    Word path,answer;
    void prepare(const Input& input){
        for(auto h:flags)legal[h]=0;
        flags.clear();auto mate=wingmatching::unrank(input.rank);
        std::array<unsigned,24> order{};std::array<Mask,12> edges{};Mask h=0;unsigned j=0;
        for(unsigned i=0;i<24;++i)if(i<mate[i]){order[j]=i;order[j+12]=mate[i];edges[j++]=(1u<<i)|(1u<<mate[i]);h|=1u<<i;}
        if(wingmatching::sign(order)!=int(input.parity))h^=edges[10];
        for(int k=0;k<1024;++k){if(k)h^=edges[std::countr_zero(unsigned(k))]^edges[10];flags.push_back(half(h,full));legal[flags.back()]=1;}
    }
    bool suffix(Centre x,const Perm& back,unsigned rem,int prev,unsigned offset=0){
        auto found=ball.middle.find(x);
        if(found!=ball.middle.end()){
            Lut lut(back);
            for(auto [h,d]:found->second)if(legal[half(lut(h),full)]){
                answer=path;
                while(d){bool ok=false;for(int m=0;m<36&&!ok;++m){auto y=ball.advance(x,m);Mask v=half(ball.wings[m](h),full);auto next=ball.middle.find(y);if(next==ball.middle.end())continue;
                    for(auto [cut,cost]:next->second)if(v==cut&&cost+1==d){answer.push_back(m);x=y;h=v;--d;ok=true;break;}}
                    check(ok,"backward predecessor");}
                return true;
            }
        }
        if(!rem)return false;
        for(unsigned j=0;j<36;++j){int m=(j+offset)%36,f=m/3;if(prev>=0&&f%3==prev%3&&f<=prev)continue;
            auto y=ball.advance(x,m);if(rem==1&&!ball.middle.contains(y))continue;
            Perm next;for(int j=0;j<24;++j)next[j]=back[ball.pulls[m][j]];
            path.push_back(m);if(suffix(y,next,rem-1,f,offset))return true;path.pop_back();}
        return false;
    }
    bool solve(const Input& in,int depth,unsigned variant,int direct){
        prepare(in);path.clear();answer.clear();auto x=pack(in.a,in.b|in.c,in.parity);Perm back{};for(int i=0;i<24;++i)back[i]=i;
        if(direct>=0)return suffix(x,back,direct-ball.back,-1,variant);
        check(home.at(x)==depth,"initial layer");for(int k=depth;k>0;--k){bool ok=false;
            for(unsigned j=0;j<36;++j){int m=(j+variant)%36;auto y=ball.advance(x,m);auto next=home.find(y);if(next==home.end()||next->second!=k-1)continue;
                path.push_back(m);x=y;Perm tmp;for(int i=0;i<24;++i)tmp[i]=back[ball.pulls[m][i]];back=tmp;ok=true;break;}
            check(ok,"missing centre predecessor");}
        return suffix(x,back,7-ball.back,-1);
    }
};
int main(int argc,char**argv){try{
    check(argc==7||argc==8,"args: geometry cases depth variant workers output [direct-budget]");int direct=argc==8?std::stoi(argv[7]):-1;check(direct==-1||direct==9,"direct budget");int depth=std::stoi(argv[3]);unsigned variant=std::stoul(argv[4]),workers=std::stoul(argv[5]);check(depth>=1&&depth<=4&&workers>=1&&workers<=32,"range");
    std::ifstream geo(argv[1]),file(argv[2]);Meet ball(geo,8,nullptr,0);std::unordered_map<Centre,int> home;std::vector<Centre> layer;
    for(auto [x,h]:ball.roots)if(home.emplace(x,0).second)layer.push_back(x);
    for(int k=1;k<=depth;++k){std::vector<Centre> next;for(auto x:layer)for(int m=0;m<36;++m){auto y=ball.advance(x,m);if(home.emplace(y,k).second)next.push_back(y);}next.swap(layer);}
    std::vector<Input> inputs;Input u;while(file>>u.id>>u.a>>u.b>>u.c>>u.parity>>u.rank)inputs.push_back(u);check(file.eof()&&!inputs.empty(),"input");
    std::ofstream out(argv[6]);std::atomic<size_t> cursor=0;std::mutex writing;std::vector<std::thread> pool;
    for(unsigned w=0;w<workers;++w)pool.emplace_back([&]{Solver s{ball,home, std::vector<unsigned char>(1u<<23),{},{},{}};for(;;){auto i=cursor.fetch_add(1);if(i>=inputs.size())break;auto& t=inputs[i];check(s.solve(t,depth,variant,direct),"no seven-turn entry");std::lock_guard lock(writing);out<<t.id<<' '<<t.rank;for(auto m:s.answer)out<<' '<<m;out<<'\n';}});
    for(auto& t:pool)t.join();
    check(bool(out),"write");
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
