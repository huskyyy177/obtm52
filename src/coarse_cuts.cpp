// Wing cuts valid for EVERY internal split of a chosen face pair, in ONE
// fixed aligned partition. Per split endpoints carry the same physical H.
#include "geometry.hpp"
#include <fstream>
#include <filesystem>
#include <iostream>
using namespace cube;
int main(int argc, char **argv) {
    try {
        check(argc >= 4 && argc <= 7, "coarse_cuts aligned-cuts transports binary-costs");
        std::ifstream in(argv[1]);
        const unsigned N = 1u << 23;
        std::vector<std::vector<unsigned char>> costs(10, std::vector<unsigned char>(N, 255));
        int i, d;
        Mask h;
        while (in >> i >> h >> d) {
            check(i >= 0 && i < 10 && std::popcount(h) == 12 && h == half(h, full) && 0 <= d && d <= 8,
                  "aligned cut");
            auto &v = costs[i][h];
            check(v == 255, "duplicate cut");
            v = (unsigned char)d;
        }
        check(in.eof(), "partial cut table");
        if (argc >= 5)
            for (unsigned j = 0; j < costs.size(); ++j) {
                std::ofstream f(std::filesystem::path(argv[4]) / (std::to_string(j) + ".u8"),
                                std::ios::binary);
                f.write((char *)costs[j].data(), N);
                f.close();
                check(bool(f), "individual cost table");
            }
        std::ifstream tr(argv[2]);
        std::array<std::vector<unsigned char>, 3> guaranteed;
        auto handles = combinations(23, 12);
        for (auto &t : guaranteed)
            t.resize(N, 0);
        std::array<unsigned, 3> counts{};
        std::ofstream cells;
        if (argc >= 6)
            cells.open(argv[5], std::ios::binary);
        int axis, k, j;
        while (tr >> axis >> k >> j) {
            Perm w{};
            for (auto &v : w)
                tr >> v;
            check(axis >= 0 && axis < 3 && unsigned(k) == counts[axis]++ && 0 <= j && j < 10 && tr,
                  "transport");
            auto t = w;
            std::sort(t.begin(), t.end());
            for (int b = 0; b < 24; ++b)
                check(t[b] == b, "not permutation");
            Lut s(w);
            auto &g = guaranteed[axis];
            std::vector<unsigned char> cell(N, 255);
            for (Mask v : handles) {
                auto r = half(s(v), full);
                g[r] = std::max(g[r], costs[j][v]);
                cell[r] = costs[j][v];
            }
            if (argc >= 6) {
                cells.write((char *)cell.data(), N);
                check(bool(cells), "physical split table write");
            }
        }
        check(tr.eof() && counts == std::array<unsigned, 3>{35, 35, 35}, "missing axis split");
        std::vector<unsigned char> best(N, 255);
        std::array<unsigned, 9> n{};
        for (auto h0 : handles) {
            auto v = std::min({guaranteed[0][h0], guaranteed[1][h0], guaranteed[2][h0]});
            best[h0] = v;
            if (v <= 8)
                ++n[v];
        }
        if (argc == 7) {
            std::ofstream fixed(argv[6], std::ios::binary);
            for (Mask z : handles)
                best[z] = guaranteed[0][z];
            fixed.write((char *)best.data(), N);
            fixed.close();
            check(bool(fixed), "fixed-axis common costs");
            for (Mask z : handles)
                best[z] = std::min({guaranteed[0][z], guaranteed[1][z], guaranteed[2][z]});
        }
        std::ofstream out(argv[3], std::ios::binary);
        out.write((char *)best.data(), best.size());
        out.close();
        check(bool(out), "cost write");
        for (int b = 0; b <= 8; ++b)
            std::cout << b << ' ' << n[b] << '\n';
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
