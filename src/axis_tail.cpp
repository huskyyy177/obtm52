// Intersect the three choices of distinguished color pair in the published L12.
#include "phase1_codec.hpp"
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <optional>
#include <sstream>
#include <tuple>

using namespace cube;
namespace fs = std::filesystem;

namespace {
struct Row { U64 id; int weight; };
struct Splits { std::array<U64,3> bad{}; };
using Triple = std::array<Mask,3>;
using namespace phase1;
constexpr U64 universe = 735471ull * 12870 / 6 * 2 * nc * nc * nc;

std::vector<Row> read_rows(const fs::path& path) {
    std::ifstream f(path);
    std::string s;
    check(bool(std::getline(f,s)) && s == "dense_id\torbit_weight", "bad L12 header");
    std::vector<Row> rows;
    while (std::getline(f,s)) {
        Row r{};
        std::istringstream in(s);
        std::string extra;
        check(bool(in >> r.id >> r.weight) && !(in >> extra), "bad L12 row");
        check(r.weight > 0 && 48 % r.weight == 0, "bad orbit weight");
        check(rows.empty() || rows.back().id < r.id, "unsorted/duplicate dense id");
        rows.push_back(r);
    }
    check(rows.size() == 17470, "incomplete L12 input");
    return rows;
}


U64 key(Mask a, Mask b, int parity) {
    return (U64(a)<<25) | (U64(b)<<1) | parity;
}
Triple unpack(U64 k) {
    Mask a=Mask(k>>25), b=Mask(k>>1)&full;
    return {a,b,full^a^b};
}

struct Analysis {
    Codec codec;
    std::map<U64,Splits> buckets; // two smallest masks, plus physical wing parity
    U64 raw_count=0, dense_count=0;
    int a_orbits=0;

    void insert_orbit(Mask a, Mask b, Mask c, int parity, int weight) {
        std::set<std::tuple<U64,int,int>> orbit;
        for (const Perm& sym : codec.group) {
            Mask x=image(a,sym), y=image(b,sym), z=image(c,sym);
            Triple t{x,y,full^x^y};
            std::sort(t.begin(),t.end());
            int slot=static_cast<int>(std::find(t.begin(),t.end(),x)-t.begin());
            orbit.emplace(key(t[0],t[1],parity),slot,codec.split_rank(z,x));
        }
        check(static_cast<int>(orbit.size())==weight, "dense-id / orbit-weight mismatch");
        for (auto [k,axis,split] : orbit) {
            U64 bit=1ull<<split;
            auto& bad=buckets[k].bad[axis];
            check(!(bad&bit), "different dense ids produced the same enhanced state");
            bad |= bit;
        }
        raw_count+=orbit.size();
    }

    void decode(const std::vector<Row>& rows, std::ostream& reps) {
        std::vector<unsigned char> seen(1u<<24);
        size_t row=0;
        reps << "dense_id\tweight\tA\tB\tC\tparity\n";
        for (Mask a : combinations(24,8)) {
            if (seen[a]) continue;
            ++a_orbits;
            std::vector<int> stabilizer;
            for (size_t s=0; s<codec.group.size(); ++s) {
                Mask other=image(a,codec.group[s]);
                seen[other]=1;
                if (a==other) stabilizer.push_back(static_cast<int>(s));
            }
            bool trivial=stabilizer.size()==1;
            std::vector<int> tails;
            if (!trivial) tails=codec.tails(a,stabilizer);
            U64 end=dense_count+2*(trivial ? pairs : tails.size());
            while (row<rows.size() && rows[row].id<end) {
                auto [id,w]=rows[row++];
                U64 offset=id-dense_count, idx=offset/2;
                int pair=trivial ? static_cast<int>(idx) : tails.at(idx);
                Mask b=deposit(codec.bs[pair/nc],full^a), c=deposit(codec.cs[pair%nc],a);
                int p=static_cast<int>(offset&1);
                reps<<id<<'\t'<<w<<'\t'<<a<<'\t'<<b<<'\t'<<c<<'\t'<<p<<'\n';
                insert_orbit(a,b,c,p,w);
            }
            dense_count=end;
        }
        check(row==rows.size() && a_orbits==15582 && dense_count==6902491710ull,
              "dense orbit numbering is not the published coordinate");
        check(raw_count==835104, "wrong size of expanded L12");
    }

    void report(std::ostream& out, std::ostream& joint) const {
        std::array<U64,4> hist{};
        U64 joint_buckets=0;
        joint << "A\tB\tD\tparity\tsplits_A\tsplits_B\tsplits_D\n";
        for (const auto& [k,rec] : buckets) {
            std::array<int,3> n{};
            for (int i=0;i<3;++i) n[i]=std::popcount(rec.bad[i]);
            for (unsigned choice=1;choice<8;++choice) {
                U64 ways=1;
                for (int i=0;i<3;++i) ways*=((choice>>i)&1) ? n[i] : nc-n[i];
                hist[std::popcount(choice)]+=ways;
            }
            if (n[0] && n[1] && n[2]) {
                ++joint_buckets;
                auto t=unpack(k);
                joint<<t[0]<<'\t'<<t[1]<<'\t'<<t[2]<<'\t'<<(k&1);
                for (U64 v:rec.bad) joint<<'\t'<<v;
                joint<<'\n';
            }
        }
        hist[0]=universe-hist[1]-hist[2]-hist[3];
        check(hist[1]+2*hist[2]+3*hist[3]==raw_count*nc*nc,
              "inconsistent count of L12 incidences after completing the other two splits");
        out<<"{\n  \"metric\": \"OBTM\",\n  \"stage\": \"enhanced phase 1, any of three opposite color pairs\",\n"
           <<"  \"a_orbits\": "<<a_orbits<<",\n  \"dense_orbits\": "<<dense_count
           <<",\n  \"l12_orbits\": 17470,\n  \"l12_raw\": "<<raw_count
           <<",\n  \"partition_parity_keys_touching_l12\": "<<buckets.size()
           <<",\n  \"partition_parity_keys_with_three_hard_axes\": "<<joint_buckets
           <<",\n  \"unlabelled_split_triples_with_parity\": "<<universe
           <<",\n  \"exactly_k_axes_at_12\": ["<<hist[0]<<", "<<hist[1]<<", "<<hist[2]<<", "<<hist[3]<<"]\n}\n";
    }
};
}

int main(int argc, char** argv) {
    try {
        check(argc==3, "usage: axis_tail data/all_l12.tsv OUTPUT_DIRECTORY");
        auto rows=read_rows(argv[1]);
        fs::path dir=argv[2]; fs::create_directories(dir);
        std::ofstream reps(dir/"representatives.tsv"), joint(dir/"joint12.tsv"), json(dir/"axis_tail.json");
        check(reps && joint && json, "cannot open output file");
        Analysis run;
        run.decode(rows,reps); run.report(json,joint);
        reps.close(); joint.close(); json.close();
        check(reps && joint && json, "output write failed");
    } catch (const std::exception& e) { std::cerr<<e.what()<<'\n'; return 1; }
}
