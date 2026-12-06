// Constructive centre geodesics in the full, published first-stage table.
// The physical words can be replayed without the distance data.
#include "phase1_distance.hpp"
#include "return_geometry.hpp"
#include <filesystem>
#include <iostream>
#include <sstream>
#include <atomic>
#include <thread>
using namespace phase1;
using namespace returnsearch;
namespace fs=std::filesystem;
struct Problem {int id;Mask a,b,c;unsigned sign;};
struct RouteSearch {
    const DistanceTable& table;
    const Geometry& geo;
    std::map<Centre,Mask> targets;
    const std::map<Centre,unsigned>& direct;
    int maxWords,extra,shellDepth;
    bool diversify=false;
    std::array<int,20> word{};
    std::ofstream file;
    unsigned count=0;
    void paths(Centre x,int left,int used,int prev,bool useShell) {
        if(count>=unsigned(maxWords))return;
        if(left==0){
            if(useShell ? !direct.contains(x) : !targets.contains(x))return;
            file<<word[0];for(int j=1;j<used;++j)file<<' '<<word[j];file<<'\n';++count;return;
        }
        for(int k=0;k<27;++k){int m=diversify?(k*7+int((x^(x>>23)^(x>>13))%27))%27:k;int family=m/3;
            if(prev>=0 && prev%3==family%3 && family<=prev)continue;
            Centre z=geo.advance(x,m);if(table.distance(Mask(z>>25),Mask(z>>1)&full,z&1)>unsigned(left-1+(useShell?shellDepth:0)))continue;
            word[used]=m;paths(z,left-1,used+1,family,useShell);if(count>=unsigned(maxWords))break;
        }
    }
    void solve(const Problem& p,const fs::path& dir){
        auto x=pack(p.a,p.b|p.c,p.sign);int d=table.distance(p.a,p.b|p.c,p.sign);
        check(d>=0&&d+extra<int(word.size()),"invalid initial distance");
        file.open(dir/(std::to_string(p.id)+".words"));check(bool(file),"create word file");count=0;
        for(int n=d-shellDepth;n<=d-shellDepth+extra && count<unsigned(maxWords);++n)paths(x,n,0,-1,shellDepth>0);
        check(count>0 && file,"no geodesic emitted");file.close();
    }
};
int main(int argc,char**argv){try{
    check(argc==8 || argc==9 || argc==10,"args: distance geometry cases directory max-words extra threads [one-step shell]");DistanceTable dt(argv[1]);std::ifstream input(argv[2]);Geometry geo(input,0,nullptr,0);
    std::map<Centre,Mask> roots;for(auto [x,h]:geo.roots){roots.emplace(x,h);check(dt.distance(Mask(x>>25),Mask(x>>1)&full,x&1)==0,"literal root not at zero");}
    std::map<Centre,unsigned> direct;int shell=argc==10?std::stoi(argv[9]):int(argc==9);
    if(argc>=9){std::ifstream f(argv[8]);int i;Mask a,b,c;unsigned sign;
        while(f>>i>>a>>b>>c>>sign)direct[pack(a,b|c,sign)]=i;
        check(f.eof() && shell>=1 && shell<=4 && direct.size()==std::array<unsigned,5>{18,69,1065,14568,189681}[shell],"wrong raw shell size");}
    std::ifstream cases(argv[3]);std::vector<Problem> jobs;Problem x{};std::set<int> ids;
    while(cases>>x.id>>x.a>>x.b>>x.c>>x.sign){check(std::popcount(x.a)==8&&std::popcount(x.b)==8&&std::popcount(x.c)==4&&(x.a&x.b)==0&&(x.c&x.a)==x.c&&x.sign<=1&&ids.insert(x.id).second,"invalid centre projection");jobs.push_back(x);}
    check(cases.eof()&&!jobs.empty(),"missing work");fs::create_directories(argv[4]);int cap=std::stoi(argv[5]),extra=std::stoi(argv[6]),threads=std::stoi(argv[7]);
    check(cap>0&&extra>=0&&extra<=2&&threads>=1&&threads<=32,"invalid bounds");std::atomic<size_t> cursor=0;std::vector<std::thread> workers;
    for(int t=0;t<threads;++t)workers.emplace_back([&]{RouteSearch search{dt,geo,roots,direct,cap,extra,shell,std::getenv("CUBE_DIVERSE_ROUTES")!=nullptr,{}, {},0};
        for(;;){auto i=cursor.fetch_add(1);if(i>=jobs.size())break;search.solve(jobs[i],argv[4]);}});
    for(auto& t:workers)t.join();
    std::cout<<"checked roots and wrote "<<jobs.size()<<" families\n";
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
