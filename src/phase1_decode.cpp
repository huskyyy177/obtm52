// Decode requested phase-1 identifiers using the published colex orbit index.
#include "phase1_codec.hpp"
#include <fstream>
#include <iostream>
using namespace phase1;
int main(int argc,char** argv){try{
    check(argc==3,"usage: phase1_decode sorted-dense-ids output");
    std::ifstream input(argv[1]);std::ofstream out(argv[2]);std::vector<U64> ids;U64 id;
    while(input>>id){check(ids.empty() || ids.back()<id,"ids must be distinct and sorted");ids.push_back(id);}
    check(input.eof()&&!ids.empty()&&out,"invalid input/output");
    Codec codec;std::vector<bool> seen(1u<<24);size_t pos=0;U64 start=0;
    for(Mask a:combinations(24,8)){
        if(seen[a])continue;
        std::vector<int> fix;for(int g=0;g<48;++g){auto x=image(a,codec.group[g]);seen[x]=true;if(x==a)fix.push_back(g);}
        std::vector<int> tails;if(fix.size()>1)tails=codec.tails(a,fix);
        U64 end=start+2*(fix.size()==1?pairs:tails.size());
        while(pos<ids.size()&&ids[pos]<end){id=ids[pos++];int rank=int((id-start)/2);if(fix.size()>1)rank=tails.at(rank);
            Mask b=deposit(codec.bs[rank/nc],full^a),c=deposit(codec.cs[rank%nc],a);
            out<<id<<' '<<a<<' '<<b<<' '<<c<<' '<<(id&1)<<'\n';}
        start=end;
    }
    check(start==6902491710ull&&pos==ids.size()&&out,"incomplete decoding");
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
