// Verify centre words on the physical 36-move model and pull every usable
// balanced wing cut back to the same start; then certify all 23!! matchings.
#include "matching_support.hpp"
#include "return_geometry.hpp"
#include <atomic>
#include <filesystem>
#include <iostream>
#include <mutex>
#include <sstream>
#include <thread>
#include <cstdlib>
using namespace returnsearch;
namespace fs=std::filesystem;
using matching_support::MatchingSupport;
struct Problem {int id; Mask a,b,c;unsigned sign;};
struct Inputs : Geometry {
    std::array<Perm,36> pull;
    std::array<std::array<std::vector<Mask>,7>,6> cuts;
    struct Transport {unsigned representative; Perm back;};
    std::vector<Transport> intoRaw;
    std::vector<std::array<std::vector<Mask>,12>> shell;
    std::map<Centre,unsigned> shellId;
    void add_shell(const char* cases,const char* masks,bool transport){
        std::ifstream f(cases),g(masks);int i,d;Mask a,b,c,h;unsigned p;
        while(f>>i>>a>>b>>c>>p){check(i==int(intoRaw.size()) && shellId.emplace(pack(a,b|c,p),unsigned(i)).second,"duplicate shell coordinate");
            Transport t{};
            if(transport){f>>t.representative;for(auto& j:t.back) f>>j;
                auto sorted=t.back;std::sort(sorted.begin(),sorted.end());for(int j=0;j<24;++j)check(sorted[j]==j,"transport is not a permutation");}
            else{t.representative=i;for(int j=0;j<24;++j)t.back[j]=j;}
            check(f && t.representative<20000,"shell transport");intoRaw.push_back(t);if(shell.size()<=t.representative)shell.resize(t.representative+1);}
        check(f.eof() && !shell.empty(),"empty sphere");
        while(g>>i>>h>>d){check(d>=1&&d<=11&&std::popcount(h)==12&&half(h,full)==h,"invalid shell cut");for(int n=d;n<=11;++n)shell.at(i)[n].push_back(h);}
        check(g.eof(),"shell cuts");
    }
    Inputs(std::istream& in,const char* data): Geometry(in,0,nullptr,0){
        for(int m=0;m<36;++m)for(int i=0;i<24;++i)pull[m][std::countr_zero(wings[m](1u<<i))]=i;
        std::ifstream cutfile(data);int index,cost;Mask h;
        while(cutfile>>index>>h>>cost){check(index>=0&&index<6&&cost>=0&&cost<=6&&std::popcount(h)==12&&half(h,full)==h,"bad return mask");
            for(int b=cost;b<=6;++b)cuts[index][b].push_back(h);}
        check(cutfile.eof()&&cuts[5][6].size()>40000,"missing return cuts");
    }
    void apply(Centre& x,Perm& back,int m) const {
        x=advance(x,m);Perm next;for(int j=0;j<24;++j)next[j]=back[pull[m][j]];back=next;
    }
    void frame(Centre& x,Perm& back) const {
        Mask a=Mask(x>>25);
        if(a==255){apply(x,back,24);apply(x,back,35);}
        else if(a==0xff00){apply(x,back,18);apply(x,back,29);}
        check(endpoints.contains(x),"physical word misses enhanced target");
    }
};
struct Result {unsigned words=0,initial=0,remaining=0;};
Result certify(const Inputs& g, const Problem& p,const fs::path& dir,int budget,int depth){
    auto path=dir/(std::to_string(p.id)+".words");std::ifstream input(path);check(bool(input),"missing physical words");std::string line;
    MatchingSupport test;unsigned words=0;
    while(std::getline(input,line)){
        std::istringstream row(line);int m,cost=0;Perm back{};for(int j=0;j<24;++j)back[j]=j;
        Centre x=pack(p.a,p.b|p.c,p.sign);
        while(row>>m){check(0<=m&&m<36,"bad move");g.apply(x,back,m);++cost;}
        check(row.eof()&&cost>0,"unreadable word");int tail=budget-cost;
        if(tail<0)continue;
        const std::vector<Mask>* masks;
        if(g.shell.empty()){g.frame(x,back);check(tail<=6,"endpoint budget");masks=&g.cuts[g.endpoints.at(x)][tail];}
        else{check(tail<=11 && g.shellId.contains(x),"unexpected terminal sphere");const auto& s=g.intoRaw[g.shellId.at(x)];
            Perm normalized{};for(int j=0;j<24;++j)normalized[j]=back[s.back[j]];back=normalized;masks=&g.shell[s.representative][tail];}
        Lut act(back);for(Mask h:*masks)test.residual[half(act(h),full)]=0;
        ++words;
    }
    check(input.eof() && words>0,"empty eligible family");std::erase_if(test.pending,[&](Mask h){return !test.residual[h];});
    if(const char* prefix=std::getenv("CUBE_FAMILY_BITMAP_DIR")){
        std::ofstream bitmap(fs::path(prefix)/(std::to_string(p.id)+".bin"),std::ios::binary);
        std::vector<unsigned char> covered(test.residual.size());
        for(Mask h:combinations(23,12))covered[h]=!test.residual[h];
        bitmap.write(reinterpret_cast<const char*>(covered.data()),covered.size());check(bool(bitmap),"could not write physical cuts");
    }
    unsigned initial=unsigned(test.pending.size());
    for(int d=1;d<=depth;++d){
        if(test.pending.size()<1024)break;
        test.certify(d);
    }
    return {words,initial,unsigned(test.pending.size())};
}
int main(int argc,char**argv){try{
    check(argc==9||argc==11||argc==12,"args: geometry return-cuts cases words budget support-depth workers output [shell and shell cuts]");
    std::ifstream in(argv[1]),cases(argv[3]);Inputs g(in,argv[2]);int budget=std::stoi(argv[5]),depth=std::stoi(argv[6]),threads=std::stoi(argv[7]);
    if(argc>=11)g.add_shell(argv[9],argv[10],argc==12);
    check(budget>0&&depth>=0&&depth<=12&&threads>0&&threads<=32,"range");
    std::vector<Problem> jobs;Problem x;while(cases>>x.id>>x.a>>x.b>>x.c>>x.sign)jobs.push_back(x);
    check(cases.eof()&&!jobs.empty(),"missing cases");std::ofstream out(argv[8]);check(bool(out),"cannot open results");
    std::atomic<size_t> cursor=0;std::mutex writing;std::vector<std::thread> workers;
    for(int j=0;j<threads;++j)workers.emplace_back([&]{for(;;){size_t i=cursor.fetch_add(1);if(i>=jobs.size())break;
        auto r=certify(g,jobs[i],argv[4],budget,depth);std::lock_guard lock(writing);
        out<<jobs[i].id<<' '<<r.words<<' '<<r.initial<<' '<<r.remaining<<std::endl;}});
    for(auto& thread:workers)thread.join();
    check(bool(out),"result write failed");
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
