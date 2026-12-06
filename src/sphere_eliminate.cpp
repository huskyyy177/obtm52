// Run the exact signed elimination on an entire sphere, stopping a row as
// soon as one true missed matching is found. A zero flag exhausts its tree.
#include "signed_eliminate.hpp"
#include <sstream>
#include <map>
#include <filesystem>
namespace fs = std::filesystem;
int main(int argc, char **argv) {
    try {
        check(argc == 7,
              "sphere_eliminate cuts source-order cap total-threads output-directory rows-per-batch");
        std::ifstream f(argv[1]), order(argv[2]);
        int cap = std::stoi(argv[3]), threads = std::stoi(argv[4]), batch = std::stoi(argv[6]);
        check(batch >= 1 && batch <= 32 && threads >= batch, "workers");
        std::vector<std::pair<int, int>> translate;
        int id, par;
        while (order >> id >> par)
            translate.emplace_back(id, par);
        check(order.eof() && !translate.empty(), "sphere row map");
        std::vector<std::vector<Mask>> cut(translate.size());
        int j, b;
        Mask h;
        while (f >> j >> h >> b) {
            if (b <= cap)
                cut.at(j).push_back(h);
        }
        check(f.eof(), "cut list");
        fs::path where = argv[5];
        fs::create_directories(where);
        std::atomic<unsigned> cursor = 0;
        std::vector<std::thread> pool;
        for (int t = 0; t < batch; ++t)
            pool.emplace_back([&] {
                for (;;) {
                    auto i = cursor.fetch_add(1);
                    if (i >= translate.size())
                        break;
                    auto [k, sg] = translate[i];
                    auto log = where / (std::to_string(k) + ".txt");
                    std::vector<unsigned char> hit(1u << 23);
                    for (auto m : cut[i])
                        hit[m] = 1;
                    Planes root;
                    for (auto &v : root)
                        v.resize(words(12));
                    for (auto m : combinations(23, 12))
                        for (auto z : {m, full ^ m}) {
                            root[sg ^ 1][z >> 6] |= 1ull << (z & 63);
                            if (!hit[m])
                                root[sg][z >> 6] |= 1ull << (z & 63);
                        }
                    std::atomic<bool> found = false;
                    std::atomic<int> start = 0;
                    std::vector<std::thread> team;
                    U64 witness = 0;
                    for (int v = 0; v < threads / batch; ++v)
                        team.emplace_back([&] {
                            Search s;
                            s.stop = &found;
                            int old = -1;
                            bool valid = false;
                            for (;;) {
                                int num = start.fetch_add(1);
                                if (num >= 483 || found.load(std::memory_order_relaxed))
                                    break;
                                int y = num / 21;
                                if (old != y) {
                                    valid = child(root, s.space[11], 12, y);
                                    old = y;
                                }
                                if (!valid)
                                    continue;
                                s.mate[23] = y;
                                s.mate[y] = 23;
                                s.choose(s.space[11], full ^ (1u << 23) ^ (1u << y), 11, num % 21);
                            }
                            if (!s.missed.empty())
                                witness = s.missed.front();
                        });
                    for (auto &w : team)
                        w.join();
                    if (found)
                        check(!hits(unrank(witness), hit, sg), "false negative witness");
                    std::ofstream out(log);
                    out << k << ' ' << cut[i].size() << ' ' << int(found) << ' ' << witness << '\n';
                    out.close();
                    check(bool(out), "output");
                }
            });
        for (auto &t : pool)
            t.join();
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
