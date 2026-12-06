// Exact distribution of the best of the three distinguished centre axes.
// Binary table: source proof-artifacts-v1, shape checked by the Python caller.
#include "phase1_hist.hpp"
#include <fstream>
#include <iostream>
#include <map>
using namespace phase1;
constexpr U64 universe=135277939046250ull;

// For externally certified (A,B,C,p) orbits, add split counts only to
// the affected axis partitions. Counts by distance still come from the
// complete table. Handle each unordered partition with its actual weight.
void restricted_census(const Codec& codec,const OrbitTables& t,const char* path){
    using Key=std::array<Mask,4>;
    struct Counts {std::array<U64,3> full52{},full51{},short12{};};
    std::map<Key,Counts> affected;std::ifstream file(path);Mask a,b,c;unsigned sign,d,best;unsigned jobs=0;
    while(file>>a>>b>>c>>sign>>d>>best){
        check(d==11||d==12,"certified shell");check((best==15||best==16)&&sign<=1,"entry budget");
        for(const auto& g:t.sym){Mask x=g(a),y=g(b),v=half(g(c),x);std::array<Mask,3> axes{x,y,full^x^y};std::sort(axes.begin(),axes.end());
            Key key{axes[0],axes[1],axes[2],sign};auto& counts=affected[key];int slot=std::find(axes.begin(),axes.end(),x)-axes.begin();
            U64 bit=1ull<<codec.split_rank(v,x);counts.full52[slot]|=bit;if(best==15){counts.full51[slot]|=bit;if(d==12)counts.short12[slot]|=bit;}}
        ++jobs;
    }
    check(file.eof()&&jobs==41760,"certified row count");
    std::array<U64,13> improved52{},improved51{};
    auto product=[](auto ns){return U64(ns[0])*ns[1]*ns[2];};
    for(const auto& [key,counts]:affected){
        std::array<std::array<unsigned,3>,7> beyond{};std::array<unsigned,3> covered52{},covered51{};
        for(int j=0;j<3;++j){const auto* bucket=t.bucket(key[j],key[(j+1)%3])+key[3]*6;
            for(int k=0;k<6;++k)beyond[k][j]=bucket[k];
            covered52[j]=std::popcount(counts.full52[j]);covered51[j]=std::popcount(counts.full51[j]);
            check(covered51[j]<=covered52[j] && covered52[j]>=bucket[5] && covered52[j]<=bucket[4],"excluded split counts");}
        // All certified projections have d>=11. Subtract them from the
        // choices beyond each threshold, then difference neighbouring layers.
        
        // For 52 the sole unresolved layer is min=11. Any d=12 axis enters
        // within 16, so the surviving triples contain three d=11 axes.
        std::array<unsigned,3> rest{};for(int j=0;j<3;++j)rest[j]=beyond[4][j]-covered52[j];
        improved52[11]+=product(beyond[4])-product(beyond[5])-product(rest);
        // The 15-step list contains d=11 and d=12; use separately stored
        // counts of those at 12 when computing the final two differences.
        std::array<U64,7> removed{};
        for(int cutoff=0;cutoff<6;++cutoff){
            for(int j=0;j<3;++j){unsigned certified=(cutoff==5)?std::popcount(counts.short12[j]):covered51[j];
                check(certified<=beyond[cutoff][j],"short projection layers");rest[j]=beyond[cutoff][j]-certified;}
            removed[cutoff]=product(beyond[cutoff])-product(rest);
        }
        for(int d=7;d<=12;++d)improved51[d]+=removed[d-7]-removed[d-6];
    }
    for(int d=7;d<=12;++d)std::cout<<"S "<<d<<' '<<improved51[d]<<'\n';
    std::cout<<"R 11 "<<improved52[11]<<'\n';
}
int main(int argc,char** argv){try{
    check(argc==2||argc==3||argc==4,"args: distance table [certified split rows | coverage bytes budget-bit]");std::ifstream in(argv[1],std::ios::binary);std::array<char,208> header{};
    in.read(header.data(),header.size());check(in&&std::string(header.data(),14)=="E4P1DISTANCEv1","distance header");
    Codec codec;std::ifstream coverage;int selected=0;
    if(argc==4){coverage.open(argv[2],std::ios::binary);selected=std::stoi(argv[3]);check(coverage&&selected>=0&&selected<4,"coverage selection");}
    OrbitTables table(in,codec,argc==4?&coverage:nullptr,selected);
    if(argc==4)check(coverage.peek()==EOF,"extra coverage bytes");
    if(argc==3){restricted_census(codec,table,argv[2]);return 0;}
    for(int d=0;d<=12;++d)std::cout<<"D "<<d<<' '<<table.rawHistogram[d]<<'\n';
    std::array<U64,6> missing{};U64 partitions=0;unsigned largest=0;std::array<Mask,4> largestKey{};U64 largestCount=0;std::vector<bool> visited(1u<<24);
    for(Mask a:combinations(24,8)){
        if(visited[a])continue;
        int stabilizer=0;for(const auto& action:table.sym){Mask ca=action(a);visited[ca]=true;stabilizer+=ca==a;}
        const U64 weight=48/stabilizer;
        for(Mask bLocal:codec.bs){
            Mask b=deposit(bLocal,full^a),c=full^a^b;
            const auto* aa=table.bucket(a,b); const auto* ab=table.bucket(b,a);const auto* ac=table.bucket(c,a);
            for(int p=0;p<2;++p)for(unsigned i=0;i<6;++i){int j=p*6+i;
                missing[i]+=weight*aa[j]*ab[j]*ac[j];
            }
            if(argc==4 && selected==0){
                for(unsigned sign=0;sign<2;++sign){unsigned j=6*sign+4;
                    unsigned size=unsigned(aa[j])*ab[j]*ac[j];
                    if(size<largest)continue;
                    std::array<Mask,3> xyz{a,b,c};std::sort(xyz.begin(),xyz.end());std::array<Mask,4> key{xyz[0],xyz[1],xyz[2],sign};
                    if(size>largest){largest=size;largestKey=key;largestCount=0;}
                    largestKey=std::min(largestKey,key);largestCount+=weight;
                }
            }
            partitions+=weight;
        }
    }
    if(argc==4&&selected==0){check(largestCount%3==0,"largest partition multiplicity");std::cout<<"H "<<largest<<' '<<largestCount/3;
        for(auto k:largestKey)std::cout<<' '<<k;
        std::cout<<'\n';}
    check(partitions==735471ull*6435,"partition incidence count");
    for(int k=0;k<6;++k){check(missing[k]%3==0,"axis counting multiplicity");
        U64 open=missing[k]/3;std::cout<<"U "<<6+k<<' '<<universe-open<<' '<<open<<'\n';}
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
