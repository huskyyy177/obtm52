// Count a sufficient fixed-axis row cover for every still-open layout at a
// smaller whole-cube budget. Enumerate spatial orbits of physical partitions.
#include "phase1_hist.hpp"
#include <fstream>
#include <iostream>
using namespace phase1;
using Triple = std::array<Mask, 3>;
struct Cell {
  U64 orbits = 0, rawPartitions = 0, rowOccurrences = 0, layouts = 0;
  unsigned largest = 0, parity = 0, chosen = 0;
  Triple example{};
};
int main(int argc, char **argv) {
  try {
    check(argc == 5,
          "shorter_obligations distances flags coarse-table whole-budget");
    const int budget = std::stoi(argv[4]), bit = 52 - budget,
              cutoff = budget - 42;
    check(49 <= budget && budget <= 51, "budget range");
    std::ifstream dist(argv[1], std::ios::binary),
        flags(argv[2], std::ios::binary), coarse(argv[3], std::ios::binary);
    std::array<char, 208> header{};
    dist.read(header.data(), header.size());
    check(dist && std::string(header.data(), 14) == "E4P1DISTANCEv1",
          "distance table header");
    Codec codec;
    OrbitTables t(dist, codec, &flags, bit);
    check(flags.peek() == EOF, "oversized flag table");
    std::vector<unsigned char> radii(t.offset.size() * size_t(nb));
    coarse.read(reinterpret_cast<char *>(radii.data()), radii.size());
    check(coarse && coarse.peek() == EOF, "coarse radii shape");
    std::vector<Mask> bases(t.offset.size(), full);
    for (Mask a : combinations(24, 8))
      bases[t.block[a]] = std::min(bases[t.block[a]], a);
    std::array<Cell, 12> counts{};
    U64 all = 0;
    for (Mask a : bases) {
      auto block = t.block[a];
      for (unsigned u = 0; u < codec.bs.size(); ++u) {
        auto b = deposit(codec.bs[u], full ^ a), c = full ^ a ^ b;
        if (a > bases[t.block[b]] || a > bases[t.block[c]])
          continue;
        Triple start{a, b, c};
        std::sort(start.begin(), start.end());
        check(start[0] == a, "representative axis");
        unsigned stabilizer = 0;
        bool minimal = true;
        for (auto &s : t.sym) {
          Triple image{s(a), s(b), s(c)};
          std::sort(image.begin(), image.end());
          if (image < start) {
            minimal = false;
            break;
          }
          stabilizer += image == start;
        }
        if (!minimal)
          continue;
        check(stabilizer && 48 % stabilizer == 0, "spatial stabilizer");
        unsigned weight = 48 / stabilizer;
        all += 2 * weight;
        int code = radii[size_t(block) * nb + u];
        auto A = t.bucket(a, b), B = t.bucket(b, c), C = t.bucket(c, a);
        for (unsigned sg = 0; sg < 2; ++sg) {
          unsigned r = (code >> (4 * sg)) & 15;
          check(r < counts.size(), "coarse radius");
          if (r + 43 <= unsigned(budget))
            continue;
          unsigned pos = sg * 6 + cutoff - 6;
          std::array<unsigned, 3> n{A[pos], B[pos], C[pos]};
          auto it = std::min_element(n.begin(), n.end());
          if (!*it)
            continue;
          auto &cell = counts[r];
          ++cell.orbits;
          cell.rawPartitions += weight;
          cell.rowOccurrences += *it;
          unsigned vol = n[0] * n[1] * n[2];
          cell.layouts += U64(weight) * vol;
          if (vol > cell.largest) {
            cell.largest = vol;
            cell.example = {a, b, c};
            cell.parity = sg;
            cell.chosen = unsigned(it - n.begin());
          }
        }
      }
    }
    check(all == 3155170590ull, "missing or duplicate partition orbit");
    for (unsigned r = 0; r < counts.size(); ++r) {
      const auto &v = counts[r];
      if (!v.orbits)
        continue;
      std::cout << r << ' ' << v.orbits << ' ' << v.rawPartitions << ' '
                << v.rowOccurrences << ' ' << v.layouts << ' ' << v.largest
                << ' ' << v.example[0] << ' ' << v.example[1] << ' '
                << v.example[2] << ' ' << v.parity << ' ' << v.chosen << '\n';
    }
  } catch (const std::exception &error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
