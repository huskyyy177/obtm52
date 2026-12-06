// Certify all perfect matchings for a family of replayed phase-1 transfers.
#include "matching_support.hpp"
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>

using namespace cube;
namespace {
using matching_support::legal_per_matching;
constexpr std::array<int,6> codes{0,18,28,46,54,56};
int code_index(int code) {
    auto it=std::find(codes.begin(),codes.end(),code);
    check(it!=codes.end(),"invalid center code"); return static_cast<int>(it-codes.begin());
}
std::array<std::vector<Mask>,6> read_good(const char* path) {
    std::ifstream in(path); check(bool(in),"cannot open good masks");
    std::array<std::vector<Mask>,6> g;
    std::string line;
    while (std::getline(in,line)) {
        std::istringstream row(line); int code; Mask h; std::string extra;
        check(bool(row>>code>>h) && !(row>>extra),"malformed good mask");
        check(h<(1u<<23) && std::popcount(h)==12,"bad mask");
        auto& v=g[code_index(code)];
        check(v.empty()||v.back()<h,"duplicate/unsorted good mask"); v.push_back(h);
    }
    constexpr int sizes[]{1194,716,912,914,912,716};
    for (int i=0;i<6;++i) check(int(g[i].size())==sizes[i],"depth-4 family incomplete");
    return g;
}
struct Coverage : matching_support::MatchingSupport {
    size_t signatures=0;
    void pullback(const char* path,const std::array<std::vector<Mask>,6>& goods,int sign) {
        std::ifstream in(path); check(bool(in),"cannot open transfers");
        std::string line;
        while (std::getline(in,line)) {
            std::istringstream row(line); int code;
            check(bool(row>>code),"missing transfer code"); Perm inv{}; Mask used=0; int parity=0;
            for (int i=0;i<24;++i) {
                int j; check(bool(row>>j) && j>=0 && j<24 && !(used&(1u<<j)),"bad transfer");
                parity^=std::popcount(used>>j)&1; used|=1u<<j; inv[j]=i;
            }
            std::string extra;
            check(!(row>>extra) && parity==sign,"transfer parity/length mismatch");
            Lut back(inv);
            for (Mask h:goods[code_index(code)]) residual[half(back(h),full)]=0;
            ++signatures;
        }
        check(signatures>0,"empty transfer file");
        std::erase_if(pending,[&](Mask h){return !residual[h];});
    }


};
}
int main(int argc,char** argv) {
    try {
        check(argc==5 || argc==6,"usage: cover GOOD4_TSV TRANSFERS_TSV INITIAL_PARITY REPORT_JSON [SUPPORT_DEPTH]");
        std::string p=argv[3]; check(p=="0" || p=="1","invalid parity");
        int depth=argc==6 ? std::stoi(argv[5]) : 1;
        check(depth>=1 && depth<=12,"support depth must be 1..12");
        Coverage c; c.pullback(argv[2],read_good(argv[1]),p=="1");
        auto rounds=c.certify(depth); bool pass=rounds.back()<legal_per_matching;
        std::ofstream out(argv[4]); check(bool(out),"cannot open output");
        out<<"{\n  \"signatures\": "<<c.signatures<<",\n  \"balanced_cuts_mod_complement\": 1352078,\n"
           <<"  \"covered_cuts\": "<<(1352078-rounds[0])<<",\n  \"support_depth\": "<<depth<<",\n  \"residual_by_round\": [";
        for (size_t i=0;i<rounds.size();++i) out<<(i?", ":"")<<rounds[i];
        out<<"],\n  \"legal_cuts_per_matching\": 1024,\n  \"all_matchings_certified\": "
           <<(pass?"true":"false")<<"\n}\n";
        out.close(); check(bool(out),"report write failed");
        // A non-certificate is not a counterexample and never exits as success.
        return pass?0:2;
    } catch (const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
}
