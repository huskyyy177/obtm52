// Exact nine-move cut ball on each requested centre representative. A shared
// four-move backwards ball and individual forwards searches meet in the
// same physical centre frame. Test the result immediately to avoid storing
// gigabytes of text cut lists. Each recorded miss is independently replayed.
#include "signed_eliminate.hpp"
#include "return_meet.hpp"
#include <filesystem>
using namespace returnsearch;
int main(int argc, char **argv) {
    try {
        check(argc == 6 || argc == 7, "sphere_metric geometry rows budget workers output [list-limit]");
        int listLimit = argc == 7 ? std::stoi(argv[6]) : 0;
        check(listLimit >= 0, "negative list limit");
        unsigned n = std::stoul(argv[3]), workers = std::stoul(argv[4]);
        check(n == 9 && workers >= 1 && workers <= 32, "search range");
        std::ifstream f(argv[1]), in(argv[2]);
        Meet common(f, n, nullptr, 0);
        common.build_near(1);
        struct Case {
            int id;
            Mask a, b, c;
            unsigned p;
        };
        Case x{};
        std::vector<Case> jobs;
        while (in >> x.id >> x.a >> x.b >> x.c >> x.p)
            jobs.push_back(x);
        check(in.eof() && !jobs.empty(), "jobs");
        std::filesystem::path dir = argv[5];
        std::filesystem::create_directories(dir);
        std::atomic<size_t> pos = 0;
        std::vector<std::thread> team;
        auto handles = combinations(23, 12);
        Perm identity{};
        for (int i = 0; i < 24; ++i)
            identity[i] = i;
        for (unsigned th = 0; th < workers; ++th)
            team.emplace_back([&] {
                std::ifstream local(argv[1]);
                Meet search(local, n, nullptr, 0);
                search.ballView = &common.middle;
                search.nearView = &common.nearMiddle;
                search.middle.clear();
                for (;;) {
                    auto k = pos.fetch_add(1);
                    if (k >= jobs.size())
                        break;
                    auto [id, a, b, c, p] = jobs[k];
                    auto dest = dir / (std::to_string(id) + ".txt");
                    auto start = pack(a, b | c, p);
                    search.visit(start, identity, 0, -1);
                    Planes root;
                    for (auto &v : root)
                        v.resize(words(12));
                    for (Mask h : handles)
                        for (Mask z : {h, full ^ h}) {
                            root[p ^ 1][z >> 6] |= 1ull << (z & 63);
                            if (search.costs[h] > n)
                                root[p][z >> 6] |= 1ull << (z & 63);
                        }
                    std::atomic<bool> found = false;
                    ::Search test;
                    test.stop = listLimit ? nullptr : &found;
                    test.listLimit = listLimit ? size_t(listLimit) + 1 : 0;
                    for (int j = 0; j < 23 && !found && (!listLimit || test.missed.size() <= size_t(listLimit)); ++j)
                        test.choose(root, full, 12, j);
                    U64 rank = 0;
                    if (found) {
                        rank = test.missed.at(0); // Hits expects a Boolean covered array.
                        std::vector<unsigned char> valid(1u << 23);
                        for (Mask h : search.changed)
                            valid[h] = 1;
                        check(!hits(unrank(rank), valid, p), "incorrect exception");
                    }
                    std::ofstream out(dest);
                    if (listLimit) {
                        bool complete = test.missed.size() <= size_t(listLimit);
                        out << id << ' ' << search.changed.size() << ' '
                            << (complete ? int(test.missed.size()) : -1);
                        if (complete) {
                            std::sort(test.missed.begin(), test.missed.end());
                            for (U64 r : test.missed) out << ' ' << r;
                        }
                        out << '\n';
                    } else {
                        out << id << ' ' << search.changed.size() << ' ' << int(bool(found)) << ' ' << rank << '\n';
                    }
                    out.close();
                    check(bool(out), "row write");
                    for (Mask h : search.changed)
                        search.costs[h] = 255;
                    search.changed.clear();
                }
            });
        for (auto &t : team)
            t.join();
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
