// Find short four-cube words from a reduced cube to the fixed stage-3 domain.
// These are positive upper-bound seeds. Reversal supplies a return word.
#include "geometry.hpp"
#include <array>
#include <bit>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <unordered_map>
using cube::check;
using U64=uint64_t;
using Slots=std::array<uint8_t,24>;
struct State { Slots w,c; bool wingParity, cornerParity; };
struct Record {int cost; U64 code;};
struct Move {Slots w,c; bool oddW,oddC;};
std::array<Move,36> moves;
constexpr std::array<int,12> fem{0,2,4,6,1,3,7,5,8,9,10,11};
std::array<int,256> maskRank;
std::array<int,70> rlRank;
std::unordered_map<U64,Record> best;
std::array<U64,8> visited{}, landed{};
void load(const char* name){
    std::ifstream in(name);
    for(auto& m:moves){
        for(auto slots:{&m.w,&m.c})for(auto& v:*slots){int x=-1;in>>x;check(0<=x&&x<24,"slot");v=x;}
        in>>m.oddW>>m.oddC;
    }
    check(bool(in),"truncated generator file");
    int rank=0;maskRank.fill(-1);
    for(int i=0;i<256;++i)if(std::popcount(unsigned(i))==4)maskRank[i]=rank++;
    rlRank.fill(-1);int j=0;
    for(int i:{0,9,14,23,27,28,41,42,46,55,60,69})rlRank[i]=j++;
}
State step(const State& x,const Move& m){
    State y{};
    for(int i=0;i<24;++i){y.w[i]=x.w[m.w[i]];y.c[i]=x.c[m.c[i]];}
    y.wingParity=x.wingParity^m.oddW;y.cornerParity=x.cornerParity^m.oddC;return y;
}
constexpr U64 invalid=~U64(0);
U64 coordinate(const State& x){
    if(x.wingParity)return invalid;
    int axes[3],colors[3]{};
    for(int j=0;j<3;++j){
        axes[j]=x.c[8*j]%3;
        for(int i=0;i<8;++i){int k=x.c[8*j+i];if(k%3!=axes[j])return invalid;
            colors[j]|=(1^(k/3))<<i;}
    }
    int frame=1^(axes[0]>axes[1])^(axes[0]>axes[2])^(axes[1]>axes[2]);
    if(frame)colors[2]^=255;
    int ru=colors[0]>>7, rf=colors[1]>>7;
    int u=maskRank[colors[0]^(ru*255)],f=maskRank[colors[1]^(rf*255)];
    int rr=maskRank[colors[2]^((ru^rf)*255)];
    if(u<0||f<0||rr<0||rlRank[rr]<0)return invalid;
    int bInv[12],seen=0,bParity=0,numFlips=0;
    for(int i=0;i<12;++i){
        int b=x.w[fem[i]+12]%12;
        if(seen>>b&1)return invalid;
        bParity^=std::popcount(unsigned(seen)>>(b+1))&1;
        seen|=1<<b;bInv[b]=i;numFlips+=x.w[fem[i]]>=12;
    }
    if(numFlips&1)return invalid;
    // Each label occurs twice overall. B contains every label, so A does too.
    U64 edge=0;for(int i=0;i<12;++i)edge|=U64(bInv[x.w[fem[i]]%12])<<(4*i);
    int bit=frame^1^bParity^x.cornerParity;
    return (edge<<15)|(((u*35+f)*12+rlRank[rr])*2+bit);
}
void walk(const State& x,int d,int maxd,int last,U64 code){
    ++visited[d];U64 k=coordinate(x);
    if(k!=invalid){
        ++landed[d];auto result=best.emplace(k,Record{d,code});
        if(!result.second && (d<result.first->second.cost || (d==result.first->second.cost && code<result.first->second.code)))
            result.first->second={d,code};
    }
    if(d==maxd)return;
    for(int m=(d?0:18);m<36;++m){int f=m/3;
        if(last>=0 && f%3==last%3 && f<=last)continue;
        walk(step(x,moves[m]),d+1,maxd,f,(code<<6)|U64(m));
    }
}
int main(int argc,char** argv){try{
    check(argc==4,"args: generators depth output");load(argv[1]);int d=std::stoi(argv[2]);check(d>=0&&d<=7,"depth range");
    State x{};int color[]={0,3,2,5,1,4};
    for(int i=0;i<24;++i){x.w[i]=i;x.c[i]=color[i/4];}
    walk(x,0,d,-1,0);
    std::vector<U64> keys;for(const auto& entry:best)keys.push_back(entry.first);
    std::sort(keys.begin(),keys.end());std::ofstream out(argv[3]);check(bool(out),"open output");
    for(U64 k:keys){const auto& v=best.at(k);out<<k<<' '<<v.cost<<' '<<v.code<<'\n';}
    check(bool(out),"writing seeds");
    for(int i=0;i<=d;++i)std::cerr<<i<<' '<<visited[i]<<' '<<landed[i]<<'\n';
    std::cerr<<"distinct "<<keys.size()<<'\n';
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
