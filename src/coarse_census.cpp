// Forget all three internal colour splits. For EACH distinguished eight-set the
// minimum of the 35 quotient distances is exactly the distance to the aligned
// three-axis partition at even wing sign. Compare all three independent minima.
#include "phase1_hist.hpp"
#include <fstream>
#include <memory>
#include <iostream>
using namespace phase1;
int main(int argc, char **argv) {
    try {
        check(argc == 2 || argc == 3 || argc == 4, "coarse_census distances [uniform flags bit]");
        Codec c;
        auto load = [](const char *path) {
            std::ifstream f(path, std::ios::binary);
            std::array<char, 208> h{};
            f.read(h.data(), 208);
            check(f && std::string(h.data(), 14) == "E4P1DISTANCEv1", "distance header");
            return f;
        };
        auto in = load(argv[1]);
        OrbitTables t(in, c, nullptr, 0, true);
        if (argc == 3) {
            std::ofstream out(argv[2], std::ios::binary);
            std::vector<unsigned char> expanded(nb);
            for (unsigned b = 0; b < t.offset.size(); ++b) {
                for (unsigned r = 0; r < nb; ++r) {
                    auto ex = t.exceptional[b];
                    unsigned k = ex == ~0u ? r : t.nontrivial[ex][r];
                    expanded[r] = t.splitMinimum[t.offset[b] / 12 + k];
                }
                out.write(reinterpret_cast<char *>(expanded.data()), expanded.size());
            }
            out.close();
            check(bool(out), "compact coarse distances");
            return 0;
        }
        std::unique_ptr<OrbitTables> enhanced;
        if (argc == 4) {
            auto in2 = load(argv[1]);
            std::ifstream flag(argv[2], std::ios::binary);
            int bit = std::stoi(argv[3]);
            check(bit >= 0 && bit < 4, "budget bit");
            enhanced = std::make_unique<OrbitTables>(in2, c, &flag, bit);
            check(flag.peek() == EOF, "oversized flag file");
        }
        std::array<U64, 13> keys{}; // Hist by coarse radius, then actual minimum depth in <=6,7,...,12.
        using Row = std::array<U64, 7>;
        std::array<Row, 13> physical{}, unlabelled{};
        std::vector<bool> vis(1u << 24);
        for (Mask a : combinations(24, 8)) {
            if (vis[a])
                continue;
            int fix = 0;
            for (auto &s : t.sym) {
                Mask v = s(a);
                vis[v] = true;
                fix += (v == a);
            }
            unsigned weight = 48 / fix;
            for (Mask local : c.bs) {
                Mask b = deposit(local, full ^ a), z = full ^ a ^ b;
                auto A = t.bucket(a, b), B = t.bucket(b, z), C = t.bucket(z, a);
                auto getu = [&](auto v) { return t.splitMinimum[(v - t.counts.data()) / 12]; };
                unsigned ds = getu(A);
                check(ds == getu(B) && ds == getu(C), "virtual distance differs by distinguished axis");
                auto at = [&](auto v) {
                    return enhanced ? enhanced->counts.data() + (v - t.counts.data()) : v;
                };
                auto ea = at(A), eb = at(B), ec = at(C);
                // Flags set a certified split's distance to 0; count by ORIGINAL
                // min depth on unflagged triples, so <=6 unflagged is not reported.
                for (int p = 0; p < 2; ++p) {
                    auto d = (ds >> (4 * p)) & 15;
                    check(d <= 12, "coarse distance");
                    keys[d] += weight;
                    unsigned prev = 42875, eprev = 42875;
                    for (int j = 0; j <= 6; ++j) {
                        int k = p * 6 + j;
                        unsigned n = j == 6 ? 0u : unsigned(A[k]) * B[k] * C[k];
                        unsigned e = j == 6 ? 0u : unsigned(ea[k]) * eb[k] * ec[k];
                        check(prev >= n && eprev >= e, "non-monotone splits");
                        physical[d][j] += U64(weight) * (prev - n);
                        if (j)
                            unlabelled[d][j] += U64(weight) * (eprev - e);
                        prev = n;
                        eprev = e;
                    }
                }
            }
        }
        U64 all = 0;
        for (unsigned d = 0; d < 13; ++d) {
            check(keys[d] % 3 == 0, "coarse multiplicity");
            all += keys[d] / 3;
            std::cout << d << ' ' << keys[d] / 3;
            for (auto *arr : {&physical, &unlabelled})
                for (U64 h : (*arr)[d]) {
                    check(h % 3 == 0, "layout multiplicity");
                    std::cout << ' ' << h / 3;
                }
            std::cout << '\n';
        }
        check(all == 3155170590ull, "coarse universe");
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
