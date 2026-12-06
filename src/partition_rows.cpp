// Audit a complete 35 x 35 x 35 unresolved centre partition. The geometry
// of a split, its exact table distance and its pre-existing label are checked.
#include "phase1_distance.hpp"
#include <fstream>
#include <iostream>
#include <sstream>
using namespace phase1;
int main(int argc,char**argv){try{
    check(argc==5,"usage: partition_rows distance labels census output");DistanceTable t(argv[1]);std::ifstream lab(argv[2],std::ios::binary),log(argv[3]);std::string line;std::array<Mask,3> masks{};unsigned sign=2;
    while(std::getline(log,line)){if(!line.starts_with("H "))continue;std::istringstream row(line.substr(2));unsigned size;U64 cnt;row>>size>>cnt>>masks[0]>>masks[1]>>masks[2]>>sign;check(row&&size==42875&&cnt>0,"partition maximum");}
    check(sign<=1&&(masks[0]|masks[1]|masks[2])==full,"invalid partition");std::ofstream out(argv[4]);
    for(int k=0;k<3;++k){Mask a=masks[k],b=half(masks[(k+1)%3],full^a);int split=0;for(Mask local:t.codec.cs){Mask c=deposit(local,a);U64 id=t.dense_id(a,b|c,sign);lab.seekg(id/2);int label=lab.get();check(label>=0&&t.distance(a,b|c,sign)==11&&((label>>(4*sign))&1)==0,"partition row already certified");
        out<<35*k+split++<<' '<<a<<' '<<b<<' '<<c<<' '<<sign<<' '<<id<<'\n';}}
    check(bool(out),"write");
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
