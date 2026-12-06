#include "phase1prune.h"
#include "phase2prune.h"
#include <iostream>
#include <string>
#include <sstream>

// Enumerate bridges in increasing length, then solve at the particular H
// endpoint. Input is a 3x3 position in public Singmaster order. Output is
// a solving word. All accepted candidates are replayed on physical stickers.
bool bridge(const kocsymm& quotient, const permcube& position, int length, int cap,
            int canon, moveseq& prefix, moveseq& answer) {
    if (length == 0) {
        if (quotient != identity_kc) return false;
        auto tail = phase2prune::solve(position,cap);
        if (tail.empty() && position != identity_pc) return false;
        answer=prefix; answer.insert(answer.end(),tail.begin(),tail.end()); return true;
    }
    int mask;
    if (phase1prune::lookup(quotient,length,mask)>length) return false;
    mask &= cubepos::cs_mask(canon);
    while (mask) {
        int m=__builtin_ffs(mask)-1;mask &= mask-1;
        auto next=quotient;next.move(m);
        auto p=position;p.move(m);prefix.push_back(m);
        if (bridge(next,p,length-1,cap,cubepos::next_cs(canon,m),prefix,answer)) return true;
        prefix.pop_back();
    }
    return false;
}
int main(int argc,char** argv) {
    if (argc!=3) return 1;
    int cap=std::stoi(argv[1]),limit=std::stoi(argv[2]);
    if (cap<0 || limit<0 || cap>20 || limit>cap) return 2;
    phase1prune::init();phase2prune::init();std::string line;
    while (std::getline(std::cin,line)) {
        if (line.rfind("SING ",0)!=0) return 3;
        cubepos actual,slotToCubie;
        if (actual.parse_Singmaster(line.c_str()+5)) return 4;
        actual.invert_into(slotToCubie);
        kocsymm kc(slotToCubie);permcube pc(slotToCubie);moveseq prefix,answer;
        bool found=false;
        for(int d=phase1prune::lookup(kc); d<=limit && !found; ++d)
            found=bridge(kc,pc,d,cap-d,CANONSEQSTART,prefix,answer);
        if(found) {
            for(auto m:answer)actual.move(m);
            if(actual!=identity_cube)return 5;
            std::cout<<"HIT "<<cubepos::moveseq_string(answer)<<std::endl;
        } else std::cout<<"MISS"<<std::endl;
    }
}
