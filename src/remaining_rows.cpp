// Cover the remaining three-axis obligations at once per spatial orbit of a
// coarse partition. On that partition it suffices to certify the fewest
// still-open splits on any single axis (the other two axes are free).
#include "phase1_hist.hpp"
#include "phase1_distance.hpp"
#include <fstream>
#include <iostream>
#include <map>
using namespace phase1;
int main(int argc, char **argv) {
    try {
        check(argc == 6, "remaining_rows enhanced-distance flags coarse-distance jobs partitions");
        std::ifstream f(argv[1], std::ios::binary), flags(argv[2], std::ios::binary);
        char h[208];
        f.read(h, 208);
        check(f && std::string(h, 14) == "E4P1DISTANCEv1", "distance header");
        Codec c;
        OrbitTables t(f, c, &flags, 0);
        check(flags.peek() == EOF, "flag shape");
        DistanceTable dt(argv[1]);
        std::ifstream coarse(argv[3], std::ios::binary);
        std::vector<unsigned char> distances(15582 * nb);
        coarse.read((char *)distances.data(), distances.size());
        check(coarse && coarse.peek() == EOF, "coarse table");
        std::vector<unsigned char> marked(dt.bytes.size());
        flags.clear();
        flags.seekg(0);
        for (size_t pos = 0; pos < marked.size();) {
            size_t n = std::min(size_t(1u << 25), marked.size() - pos);
            flags.read((char *)marked.data() + pos, n);
            check(bool(flags), "flags");
            pos += n;
        }
        std::ofstream out(argv[4]), part(argv[5]);
        check(out && part, "outputs");
        U64 layouts = 0, keys = 0, words = 0, reps = 0;
        std::array<U64, 12> by{};
        std::vector<Mask> bases;
        std::vector<bool> seen(1u << 24);
        for (Mask a : combinations(24, 8)) {
            if (seen[a])
                continue;
            bases.push_back(a);
            for (auto &s : t.sym)
                seen[s(a)] = true;
        }
        for (Mask a : bases)
            for (unsigned u = 0; u < c.bs.size(); ++u) {
                Mask b = deposit(c.bs[u], full ^ a), z = full ^ a ^ b;
                std::array<Mask, 3> A{a, b, z};
                auto bb = t.block[a];
                unsigned cod = distances[size_t(bb) * nb + u];
                if ((cod & 15) < 10 && (cod >> 4) < 10)
                    continue;
                if (a > bases[t.block[b]] || a > bases[t.block[z]])
                    continue;
                auto aa = t.bucket(a, b), ab = t.bucket(b, z), ac = t.bucket(z, a);
                if ((!aa[4] || !ab[4] || !ac[4]) && (!aa[10] || !ab[10] || !ac[10]))
                    continue;
                auto smallest = A;
                std::sort(smallest.begin(), smallest.end());
                unsigned stab = 0;
                bool good = true;
                for (const auto &s : t.sym) {
                    std::array<Mask, 3> B{s(a), s(b), s(z)};
                    std::sort(B.begin(), B.end());
                    if (B < smallest) {
                        good = false;
                        break;
                    }
                    stab += B == smallest;
                }
                if (!good)
                    continue;
                // The same spatial orbit may present two physically different support
                // slots whose raw canonical mask is equal. Canonical *sorted* mask
                // triple selects a unique raw partition; require that a is its first.
                check(a == smallest[0], "first mask not minimum");
                unsigned w = 48 / stab;
                for (unsigned p = 0; p < 2; ++p) {
                    unsigned d = (cod >> (4 * p)) & 15;
                    if (d < 10)
                        continue;
                    std::array<unsigned, 3> ns{aa[4 + 6 * p], ab[4 + 6 * p], ac[4 + 6 * p]};
                    unsigned n = *std::min_element(ns.begin(), ns.end());
                    if (!n)
                        continue;
                    int side = std::find(ns.begin(), ns.end(), n) - ns.begin();
                    Mask first = A[side], other = half(A[(side + 1) % 3], full ^ first);
                    int count = 0;
                    part << reps << ' ' << smallest[0] << ' ' << smallest[1] << ' ' << smallest[2] << ' '
                         << p << ' ' << d << ' ' << w << ' ' << ns[0] << ' ' << ns[1] << ' ' << ns[2]
                         << ' ' << side << ' ' << words << ' ' << n << '\n';
                    for (Mask local : c.cs) {
                        Mask y = deposit(local, first);
                        auto id = dt.dense_id(first, other | y, p);
                        if (dt.distance(first, other | y, p) <= 10 || (marked[id / 2] >> (4 * p) & 1))
                            continue;
                        check(dt.distance(first, other | y, p) == 11, "unhandled terminal layer");
                        out << words++ << ' ' << first << ' ' << other << ' ' << y << ' ' << p << '\n';
                        ++count;
                    }
                    check(count == int(n), "layout bucket disagrees with dense index");
                    keys += w;
                    ++reps;
                    auto total = U64(w) * ns[0] * ns[1] * ns[2];
                    layouts += total;
                    by[d] += total;
                }
            }
        out.close();
        part.close();
        check(out && part, "ledger write");
        std::cout << reps << ' ' << keys << ' ' << words << ' ' << layouts << ' ' << by[10] << ' '
                  << by[11] << '\n';
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
