// Find constructive E3 entries independent of all three real centre splits.
// A fixed FIRST eight-set is distinguished. A route to the aligned partition
// carries every real split bijectively; use only cuts shared by its 35 images.
#include "phase1_distance.hpp"
#include "return_geometry.hpp"

#include <atomic>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <mutex>
#include <memory>
#include <thread>
using namespace phase1;
using namespace returnsearch;
namespace fs = std::filesystem;
using Key = std::pair<Mask, Mask>;
struct Dist {
    Codec c;
    std::vector<Lut> sym;
    std::vector<Mask> bases;
    std::vector<unsigned char> canon = std::vector<unsigned char>(1u << 24, 255), bytes;
    std::vector<unsigned short> block = std::vector<unsigned short>(1u << 24);
    explicit Dist(const char *file) {
        for (auto &g : c.group)
            sym.emplace_back(g);
        for (Mask a : combinations(24, 8)) {
            if (canon[a] != 255)
                continue;
            auto idx = bases.size();
            bases.push_back(a);
            for (unsigned g = 0; g < 48; ++g) {
                Perm inv{};
                for (int j = 0; j < 24; ++j)
                    inv[c.group[g][j]] = j;
                auto v = image(a, inv);
                canon[v] = g;
                block[v] = idx;
            }
        }
        check(bases.size() == 15582, "coarse blocks");
        bytes.resize(bases.size() * nb);
        std::ifstream in(file, std::ios::binary);
        in.read((char *)bytes.data(), bytes.size());
        check(in && in.peek() == EOF, "coarse table");
    }
    unsigned get(Mask a, Mask b, unsigned p) const {
        auto &g = sym[canon[a]];
        Mask x = bases[block[a]], y = half(g(b), full ^ x);
        int r = c.br[subset_bits(y, full ^ x)];
        return (bytes[size_t(block[a]) * nb + r] >> (4 * p)) & 15;
    }
};
struct Inputs {
    const Dist &d;
    Geometry geom;
    std::array<Perm, 36> inverse;
    std::vector<std::vector<Mask>> cuts{9};
    std::map<Key, Perm> frame;
    Inputs(const Dist &dist, std::istream &in, const char *f, const char *table)
        : d(dist), geom(in, 0, nullptr, 0) {
        for (int m = 0; m < 36; ++m)
            for (int j = 0; j < 24; ++j)
                inverse[m][std::countr_zero(geom.wings[m](1u << j))] = j;
        std::ifstream frames(f);
        Mask a, b;
        while (frames >> a >> b) {
            Perm s{};
            for (auto &j : s)
                frames >> j;
            check(bool(frames), "frame map");
            frame[{a, b}] = s;
        }
        check(frames.eof() && frame.size() == 3, "aligned frames");
        std::ifstream cost(table, std::ios::binary);
        std::vector<unsigned char> values(1u << 23);
        cost.read((char *)values.data(), values.size());
        check(cost && cost.peek() == EOF, "aligned cut costs");
        for (Mask h : combinations(23, 12))
            for (int r = values[h]; r <= 8; ++r)
                cuts[r].push_back(h);
    }
};
struct Job {
    int id;
    Mask a, b;
    unsigned p;
};
struct Ledger {
    std::array<std::vector<std::vector<Mask>>, 105> masks;
    std::vector<Mask> splits;
    explicit Ledger(const char *file) {
        std::ifstream f(file, std::ios::binary);
        auto valid = combinations(23, 12);
        auto local = combinations(7, 4);
        for (Mask a : {255u, 65280u, 16711680u})
            for (Mask v : local)
                splits.push_back(deposit(v, a));
        std::vector<unsigned char> cost(1u << 23);
        for (auto &row : masks) {
            row.resize(9);
            f.read((char *)cost.data(), cost.size());
            check(bool(f), "short physical cost array");
            for (Mask h : valid)
                for (int b = cost[h]; b <= 8; ++b)
                    row[b].push_back(h);
        }
        check(f.peek() == EOF, "extra physical costs");
    }
};
struct Search {
    const Inputs &in;
    const Ledger *ledger;
    Mask startSplit;
    Search(const Inputs &inputs, const Ledger *l, Mask c) : in(inputs), ledger(l), startSplit(c) {}
    std::vector<unsigned char> hit = std::vector<unsigned char>(1u << 23);
    std::vector<Mask> changed;
    std::array<int, 18> word{};
    int budget = 0, limit = 0, words = 0;
    std::ofstream witness;
    void enumerate(Mask a, Mask b, unsigned p, int len, int left, int prev, const Perm &pull) {
        if (words >= limit || changed.size() > 1352078 - 1024)
            return;
        if (!left) {
            auto it = in.frame.find({a, b});
            if (it == in.frame.end() || p)
                return;
            int t = std::min(budget - len, 8);
            if (t < 0)
                return;
            const std::vector<Mask> *cuts = &in.cuts[t];
            if (ledger) {
                Mask z = startSplit;
                for (int i = 0; i < len; ++i)
                    z = in.geom.centres[word[i]](z);
                z = half(z, a);
                auto it = std::find(ledger->splits.begin(), ledger->splits.end(), z);
                check(it != ledger->splits.end(), "split at terminal");
                cuts = &ledger->masks[it - ledger->splits.begin()][t];
            }
            if (cuts->empty())
                return;
            Perm raw{};
            for (int j = 0; j < 24; ++j)
                raw[j] = ledger ? pull[j] : pull[it->second[j]];
            Lut s(raw);
            size_t before = changed.size();
            for (Mask h : *cuts) {
                auto v = half(s(h), full);
                if (!hit[v]) {
                    hit[v] = 1;
                    changed.push_back(v);
                }
            }
            if (changed.size() != before) {
                witness << t;
                for (int i = 0; i < len; ++i)
                    witness << ' ' << word[i];
                witness << '\n';
            }
            ++words;
            return;
        }
        for (int m = 0; m < 27; ++m) {
            int fam = m / 3;
            if (prev >= 0 && fam % 3 == prev % 3 && fam <= prev)
                continue;
            Mask x = in.geom.centres[m](a), y = half(in.geom.centres[m](b), full ^ x);
            unsigned q = p ^ in.geom.signs[m];
            if (in.d.get(x, y, q) > unsigned(left - 1))
                continue;
            Perm back{};
            for (int i = 0; i < 24; ++i)
                back[i] = pull[in.inverse[m][i]];
            word[len] = m;
            enumerate(x, y, q, len + 1, left - 1, fam, back);
            if (words >= limit || changed.size() > 1352078 - 1024)
                return;
        }
    }
    void run(const Job &j, int extra, const fs::path &dir) {
        int r = in.d.get(j.a, j.b, j.p);
        Perm ident{};
        for (int i = 0; i < 24; ++i)
            ident[i] = i;
        witness.open(dir / (std::to_string(j.id) + ".words"));
        for (int n = r; n <= r + extra && n <= budget && words < limit; ++n)
            enumerate(j.a, j.b, j.p, 0, n, -1, ident);
        witness.close();
        check(bool(witness), "prefix witness");
        std::ofstream bits(dir / (std::to_string(j.id) + ".u8"), std::ios::binary);
        for (auto &v : hit)
            v = v ? 0 : 255;
        bits.write((char *)hit.data(), hit.size());
        bits.close();
        check(bool(bits), "physical cut bitmap");
    }
};
int main(int argc, char **argv) {
    try {
        check(argc == 11 || argc == 12, "coarse_routes distances geometry frames common-costs cases "
                                        "budget detours cap workers directory");
        Dist d(argv[1]);
        std::ifstream geo(argv[2]);
        Inputs in(d, geo, argv[3], argv[4]);
        std::ifstream cases(argv[5]);
        std::vector<Job> jobs;
        Job j{};
        std::unique_ptr<Ledger> ledger;
        if (argc == 12)
            ledger = std::make_unique<Ledger>(argv[11]);
        while (cases >> j.id >> j.a >> j.b >> j.p) {
            check(std::popcount(j.a) == 8 && std::popcount(j.b) == 8 && !(j.a & j.b) &&
                      j.b == half(j.b, full ^ j.a) && j.p < 2,
                  "coarse job");
            jobs.push_back(j);
        }
        check(cases.eof() && !jobs.empty(), "empty jobs");
        int budget = std::stoi(argv[6]), extra = std::stoi(argv[7]), limit = std::stoi(argv[8]),
            workers = std::stoi(argv[9]);
        check(budget >= 10 && budget <= 16 && extra >= 0 && extra <= 4 && limit > 0 && workers > 0 &&
                  workers <= 32,
              "route budget");
        fs::path out = argv[10];
        fs::create_directories(out);
        std::vector<std::thread> pool;
        std::atomic<size_t> cursor = 0;
        std::mutex mu;
        for (int t = 0; t < workers; ++t)
            pool.emplace_back([&] {
                for (;;) {
                    auto k = cursor.fetch_add(1);
                    if (k >= jobs.size() * (ledger ? 35 : 1))
                        break;
                    Job j = jobs[ledger ? k / 35 : k];
                    Mask split = 0;
                    if (ledger) {
                        split = deposit(d.c.cs[k % 35], j.a);
                        j.id = j.id * 35 + k % 35;
                    }
                    Search s(in, ledger.get(), split);
                    s.budget = budget;
                    s.limit = limit;
                    s.run(j, extra, out);
                    std::lock_guard lock(mu);
                    std::cout << j.id << ' ' << s.words << ' ' << s.changed.size() << std::endl;
                }
            });
        for (auto &t : pool)
            t.join();
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
