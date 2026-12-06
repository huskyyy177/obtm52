// At a fixed physical first-stage endpoint, try every possible 4+4 split
// on a second colour axis, for every matching and a common entrance budget.
// A uniform bound on failed (split,matching) pairs applies through any
// centre-only prefix. Centre distances and all 36 moves are checked locally.
#include "return_meet.hpp"
#include "matching_support.hpp"
#include <atomic>
#include <filesystem>
#include <iostream>
#include <thread>
using namespace returnsearch;
int main(int argc,char** argv){try{
    check(argc==7,"args: geometry endpoints depth workers output-dir label");unsigned depth=std::stoul(argv[3]),workers=std::stoul(argv[4]);
    check(depth>=4&&depth<=8&&workers>=1&&workers<=32,"search ranges");
    std::ifstream in(argv[1]),cases(argv[2]);Meet mainBall(in,depth,nullptr,0);mainBall.build_near(1);
    struct Task{unsigned group,alt;Centre x,y;};std::vector<Task> jobs;unsigned i,j,p,q;Mask a,b,c,A,B,C;
    while(cases>>i>>j>>a>>b>>c>>p>>A>>B>>C>>q){check(p==q && a!=A,"bad alternative axis");jobs.push_back({i,j,pack(a,b|c,p),pack(A,B|C,q)});}
    check(cases.eof() && !jobs.empty(),"no paired-axis jobs");std::filesystem::path dir(argv[5]);std::filesystem::create_directories(dir);
    Perm identity{};for(int k=0;k<24;++k)identity[k]=k;std::atomic<size_t> cursor=0;
    std::vector<std::thread> pool;
    for(unsigned k=0;k<workers;++k)pool.emplace_back([&]{std::ifstream local(argv[1]);Meet m(local,depth,nullptr,0);m.ballView=&mainBall.middle;m.nearView=&mainBall.nearMiddle;m.middle.clear();
        for(;;){size_t n=cursor.fetch_add(1);if(n>=jobs.size())break;auto [id,alt,x,y]=jobs[n];
            m.visit(x,identity,0,-1);m.visit(y,identity,0,-1);std::sort(m.changed.begin(),m.changed.end());
            std::string stem=std::string(argv[6])+"-"+std::to_string(id)+"-"+std::to_string(alt);
            std::ofstream f(dir/(stem+".cuts"),std::ios::binary);check(bool(f),"cut file");
            f.write(reinterpret_cast<const char*>(m.changed.data()),m.changed.size()*sizeof(Mask));f.close();check(bool(f),"mask write");
            for(Mask h:m.changed)m.costs[h]=255;m.changed.clear();
        }});
    for(auto& worker:pool)worker.join();
}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}}
