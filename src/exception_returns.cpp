// Identify the exceptional matchings left by arbitrary six-move returns.
// Input ranks and output ranks use Byun's least-free-position mixed radix.
#include "wing_matching.hpp"
#include <fstream>
#include <iostream>

using namespace cube;
using namespace wingmatching;
int main(int argc,char**argv) { try {
    if ((argc==7 || argc==8) && std::string(argv[1])=="--shell") {
        int layer=std::stoi(argv[2]), maxCost=argc==8?std::stoi(argv[7]):100;
        std::ifstream sphere(argv[3]),cutfile(argv[4]),rows(argv[5]); std::ofstream out(argv[6]);
        std::vector<unsigned> parity;int depth;Mask a,b,c;unsigned sign;
        while(sphere>>depth>>a>>b>>c>>sign) if(depth==layer) parity.push_back(sign);
        check(sphere.eof() && !parity.empty(),"shell representatives");
        std::vector<std::vector<U64>> candidates(parity.size());std::vector<bool> supplied(parity.size());
        int i,n;size_t size;U64 r;
        while(rows>>depth>>i>>n>>size){
            if(depth==layer){check(!supplied.at(i),"duplicate candidate family");supplied[i]=true;}
            for(size_t j=0;j<size;++j){check(bool(rows>>r),"short candidate list");if(depth==layer)candidates.at(i).push_back(r);}
        }
        check(rows.eof() && std::find(supplied.begin(),supplied.end(),false)==supplied.end(),"incomplete candidate families");
        std::vector<unsigned char> mask(1u<<23,0); int id,cost;Mask h;
        bool more=bool(cutfile>>id>>h>>cost);
        for(unsigned j=0;j<parity.size();++j){
            std::fill(mask.begin(),mask.end(),0);
            while(more && id==int(j)) { if(cost<=maxCost)mask.at(h)=1; more=bool(cutfile>>id>>h>>cost); }
            std::vector<U64> missed;
            for(U64 rank:candidates[j]) if(!hits(unrank(rank),mask,parity[j]))missed.push_back(rank);
            out<<j<<' '<<candidates[j].size()<<' '<<missed.size();for(auto v:missed)out<<' '<<v;out<<'\n';
        }
        out.close();check(cutfile.eof() && !more && out,"shell exception output");return 0;
    }
    check(argc==6,"args: index standard full ranks.u64 survivors.u64");
    int code=std::stoi(argv[1]);check(code>=0&&code<6,"code index");
    std::vector<unsigned char> cuts(1u<<23,0);
    std::ifstream base(argv[2]),more(argv[3]);int c,d; Mask h;
    while(base>>c>>h) if(c==code) cuts.at(h)|=1;
    while(more>>c>>h>>d) if(c==code) cuts.at(h)|=2;
    check(base.eof()&&more.eof(),"cut inputs");
    check(std::find(cuts.begin(),cuts.end(),1)==cuts.end(),"full returns lost a standard mask");
    std::ifstream in(argv[4],std::ios::binary); std::ofstream out(argv[5],std::ios::binary);
    check(in && out,"rank files"); U64 total=0,left=0,r;
    while(in.read(reinterpret_cast<char*>(&r),sizeof r)) {
        unsigned flags=hits(unrank(r),cuts); check((flags&1)==0,"listed rank has a standard six-move solution");
        if(!(flags&2)) { ++left; out.write(reinterpret_cast<const char*>(&r),sizeof r); }
        ++total;
    }
    check(in.eof() && in.gcount()==0 && total>0,"bad rank list");out.close();check(bool(out),"rank output");
    std::cout<<code<<' '<<total<<' '<<left<<'\n';
} catch(const std::exception& e) { std::cerr<<e.what()<<'\n';return 1; } }
