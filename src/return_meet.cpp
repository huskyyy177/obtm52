#include "return_meet.hpp"
#include <iostream>
using namespace returnsearch;
int main(int argc,char**argv){try{
    check(argc==6 || argc==8,"args: geometry depth sphere sphere-level output [index cut]");unsigned n=std::stoul(argv[2]);check(n>=2&&n<=10,"meet depth");
    std::ifstream in(argv[1]);Meet search(in,n,argv[3],std::stoi(argv[4])); std::ofstream out(argv[5]);check(bool(out),"meet output");
    std::vector<Centre> centres(search.endpoints.size());for(auto [x,i]:search.endpoints)centres[i]=x;
    if(n>=9 || argc==8)search.build_near(1);
    if(argc==8){unsigned index=std::stoul(argv[6]);Mask h=std::stoul(argv[7]);std::vector<int> word;
        check(std::popcount(h)==12 && half(h,full)==h,"invalid witness cut");
        check(search.witness(centres.at(index),h,0,-1,out,word),"no word for requested cut");return 0;}
    Perm identity{};for(int j=0;j<24;++j)identity[j]=j;
    for(unsigned j=0;j<centres.size();++j){search.visit(centres[j],identity,0,-1);
        std::sort(search.changed.begin(),search.changed.end());
        for(Mask h:search.changed){out<<j<<' '<<h<<' '<<unsigned(search.costs[h])<<'\n';search.costs[h]=255;}
        std::cout<<j<<' '<<search.changed.size()<<std::endl;search.changed.clear();
    }
    out.close();check(bool(out),"save meet cuts");
}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}}
