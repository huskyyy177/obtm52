// Test the full return-cut family of each centre representative at a given
// entry budget. A successful matching test is a uniform seed for any prefix.
#include "matching_support.hpp"
#include <atomic>
#include <fstream>
#include <iostream>
#include <thread>
#include <mutex>
using namespace matching_support;
int main(int argc,char**argv){try{
    check((argc==7||argc==8),"usage: shell_support cuts rep-order budget depth workers out [minimum-cut-count]");std::ifstream data(argv[1]),order(argv[2]);int cap=std::stoi(argv[3]),depth=std::stoi(argv[4]),workers=std::stoi(argv[5]);
    std::vector<int> ids;int j;while(order>>j)ids.push_back(j);check(order.eof()&&!ids.empty(),"rep order");std::vector<std::vector<Mask>> cuts(ids.size());int r,d;Mask h;
    while(data>>r>>h>>d){check(r>=0&&r<int(ids.size())&&std::popcount(h)==12&&h==half(h,full),"cut input");if(d<=cap)cuts.at(r).push_back(h);}check(data.eof(),"cut file");
    std::ofstream out(argv[6]);std::atomic<size_t> cursor=0;std::mutex writing;std::vector<std::thread> threads;
    for(int t=0;t<workers;++t)threads.emplace_back([&]{for(;;){auto i=cursor.fetch_add(1);if(i>=ids.size())break;auto& group=cuts[i];std::size_t left=1352078-group.size();
        // Fail closed for sparse inputs: the support check is only a sufficient test.
        if(group.size()>=size_t(argc==8?std::stoul(argv[7]):150000)){MatchingSupport s;for(auto v:group)s.residual[v]=0;std::erase_if(s.pending,[&](Mask h){return !s.residual[h];});
            for(int k=1;k<=depth && s.pending.size()>=1024;++k)s.certify(k);
            left=s.pending.size();}
        std::lock_guard lock(writing);out<<ids[i]<<' '<<group.size()<<' '<<left<<std::endl;}});
    for(auto& t:threads)t.join();
    check(bool(out),"output file");
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
