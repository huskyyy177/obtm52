// Read physically labelled, independent short suffixes and literal prefix
// words. No heuristic or centre distance table is consulted in this replay.
#include "return_geometry.hpp"
#include <filesystem>
#include <iostream>
#include <sstream>
using namespace returnsearch;
namespace fs = std::filesystem;
int main(int argc, char **argv) {
    try {
        check(argc == 8, "replay_coarse geometry raw-suffixes cases prefix-directory budget "
                         "output-directory optional-row-or-minus-one");
        std::ifstream geometry(argv[1]);
        Geometry g(geometry, 0, nullptr, 0);
        std::map<Centre, std::vector<std::pair<Mask, int>>> tails;
        std::ifstream suffix(argv[2]);
        unsigned p;
        Mask a, b, c, h;
        int d;
        while (suffix >> a >> b >> c >> p >> h >> d) {
            check(d >= 0 && d <= 8 && std::popcount(h) == 12 && h == half(h, full), "bad suffix");
            tails[pack(a, b | c, p)].emplace_back(h, d);
        }
        check(suffix.eof() && tails.size() > 0, "empty suffix supply");
        std::array<Perm, 36> inv{};
        for (int m = 0; m < 36; ++m)
            for (int i = 0; i < 24; ++i)
                inv[m][std::countr_zero(g.wings[m](1u << i))] = i;
        std::ifstream cases(argv[3]);
        int cap = std::stoi(argv[5]), chosen = std::stoi(argv[7]);
        fs::path output = argv[6];
        fs::create_directories(output);
        int id;
        while (cases >> id >> a >> b >> c >> p) {
            if (chosen >= 0 && id != chosen)
                continue;
            std::ifstream f(fs::path(argv[4]) / (std::to_string(id) + ".words"));
            check(bool(f), "missing prefix file");
            std::string line;
            std::vector<unsigned char> hit(1u << 23, 255);
            unsigned words = 0, count = 0;
            while (std::getline(f, line)) {
                std::istringstream row(line);
                int tail, m, n = 0;
                row >> tail;
                check(row && tail >= 0 && tail <= 8, "prefix budget");
                Perm back{};
                for (int j = 0; j < 24; ++j)
                    back[j] = j;
                Centre x = pack(a, b | c, p);
                while (row >> m) {
                    check(m >= 0 && m < 36, "physical move");
                    Perm tmp{};
                    for (int j = 0; j < 24; ++j)
                        tmp[j] = back[inv[m][j]];
                    back = tmp;
                    x = g.advance(x, m);
                    ++n;
                }
                check(row.eof() && n + tail <= cap && tails.contains(x), "word endpoint or excess cost");
                Lut pull(back);
                for (auto [v, t] : tails.at(x))
                    if (t <= tail) {
                        Mask z = half(pull(v), full);
                        if (hit[z]) {
                            hit[z] = 0;
                            ++count;
                        }
                    }
                ++words;
            }
            check(f.eof() && words > 0, "empty prefixes");
            std::ofstream out(output / (std::to_string(id) + ".u8"), std::ios::binary);
            out.write((char *)hit.data(), hit.size());
            out.close();
            check(bool(out), "bitmap");
            std::cout << id << ' ' << words << ' ' << count << '\n';
        }
        check(cases.eof(), "malformed cases");
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
