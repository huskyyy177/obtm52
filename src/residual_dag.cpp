// Descend from every designated residual row. Every edge is one OBTM turn,
// followed by identification under a symmetry of the joint physical problem.
#include "phase1_distance.hpp"
#include "return_geometry.hpp"
#include <filesystem>
#include <iostream>
using namespace phase1;
using namespace returnsearch;
namespace fs = std::filesystem;
using WingPerm = std::array<unsigned char, 24>;
Centre transform(Centre x, const Lut &action) {
  auto a = action(Mask(x >> 25)), bc = action(Mask(x >> 1) & full);
  return pack(a, half(bc & a, a) | half(bc & ~a, full ^ a), x & 1);
}
int main(int argc, char **argv) {
  try {
    check(argc == 5 || argc == 6,
          "residual_dag distance geometry rows directory [joint symmetries]");
    DistanceTable table(argv[1]);
    std::ifstream geo(argv[2]), rows(argv[3]);
    Geometry g(geo, 0, nullptr, 0);
    fs::path dir(argv[4]);
    fs::create_directories(dir);
    auto identify = [&](Centre x) {
      return table.dense_id(Mask(x >> 25), Mask(x >> 1) & full, x & 1);
    };
    auto depth = [&](U64 i) {
      return unsigned(table.bytes[i / 2] >> (4 * (i & 1))) & 15;
    };
    std::vector<Lut> spatial;
    std::vector<WingPerm> wingPull;
    if (argc == 6) {
      std::ifstream syms(argv[5]);
      for (unsigned i = 0; i < 48; ++i) {
        Perm cp{}, wp{};
        for (auto &j : cp)
          syms >> j;
        for (auto &j : wp)
          syms >> j;
        check(syms &&
                  std::find(table.codec.group.begin(), table.codec.group.end(),
                            cp) != table.codec.group.end(),
              "joint frame");
        spatial.emplace_back(cp);
        for (int m = 0; m < 36; ++m) {
          WingPerm pull{};
          for (int j = 0; j < 24; ++j)
            pull[wp[std::countr_zero(g.wings[m](1u << j))]] =
                static_cast<unsigned char>(j);
          wingPull.push_back(pull);
        }
      }
      std::ofstream perms(dir / "wing-pulls.u8", std::ios::binary);
      perms.write(reinterpret_cast<const char *>(wingPull.data()),
                  wingPull.size() * 24);
      perms.close();
      check(bool(perms), "perm output");
    }
    std::vector<Centre> layer;
    std::unordered_map<U64, unsigned> index;
    unsigned row, p;
    Mask a, b, c;
    std::ofstream roots(dir / "roots.u32", std::ios::binary);
    unsigned n = 0;
    while (rows >> row >> a >> b >> c >> p) {
      check(row == n++ && p <= 1, "row ordering");
      Centre x = pack(a, b | c, p);
      U64 id = identify(x);
      check(depth(id) == 11, "unexpected root layer");
      auto [it, fresh] = index.emplace(id, unsigned(layer.size()));
      if (fresh)
        layer.push_back(x);
      roots.write(reinterpret_cast<const char *>(&it->second), 4);
    }
    roots.close();
    check(rows.eof() && n > 0 && roots, "root output");
    index.clear();
    for (unsigned d = 11; d >= 3; --d) {
      std::vector<Centre> next;
      std::vector<unsigned> offsets{0}, edges;
      std::vector<unsigned short> transports;
      std::unordered_map<Centre, unsigned char> backToRepresentative;
      std::ofstream nodes(dir / (std::to_string(d) + ".nodes"),
                          std::ios::binary);
      for (Centre x : layer) {
        U64 id = identify(x);
        nodes.write(reinterpret_cast<const char *>(&x), 8);
        nodes.write(reinterpret_cast<const char *>(&id), 8);
        if (d == 3)
          continue;
        std::array<unsigned, 36> parents{};
        unsigned count = 0;
        std::array<unsigned short, 36> codes{};
        for (int m = 0; m < 36; ++m) {
          Centre y = g.advance(x, m);
          U64 child = identify(y);
          if (depth(child) + 1 != d)
            continue;
          auto [it, fresh] = index.emplace(child, unsigned(next.size()));
          if (fresh)
            next.push_back(y);
          unsigned dest = it->second;
          if (std::find(parents.begin(), parents.begin() + count, dest) !=
              parents.begin() + count)
            continue;
          if (!spatial.empty()) {
            auto [pos, unframed] = backToRepresentative.emplace(y, 0);
            if (unframed) {
              size_t j = 0;
              while (j < spatial.size() &&
                     transform(y, spatial[j]) != next[dest])
                ++j;
              check(j < spatial.size(),
                    "centre ID has incompatible representative");
              pos->second = static_cast<unsigned char>(j);
            }
            codes[count] = static_cast<unsigned short>(36 * pos->second + m);
          }
          parents[count++] = dest;
        }
        check(count > 0, "a positive distance has no decreasing neighbour");
        edges.insert(edges.end(), parents.begin(), parents.begin() + count);
        if (!spatial.empty())
          transports.insert(transports.end(), codes.begin(),
                            codes.begin() + count);
        offsets.push_back(unsigned(edges.size()));
      }
      nodes.close();
      check(bool(nodes), "node output");
      if (d > 3) {
        auto save = [&](const char *ext, const std::vector<unsigned> &v) {
          std::ofstream f(dir / (std::to_string(d) + ext), std::ios::binary);
          f.write(reinterpret_cast<const char *>(v.data()),
                  std::streamsize(4 * v.size()));
          f.close();
          check(bool(f), "edge output");
        };
        save(".offsets", offsets);
        save(".parents", edges);
        if (!spatial.empty()) {
          std::ofstream f(dir / (std::to_string(d) + ".turns"),
                          std::ios::binary);
          f.write(reinterpret_cast<const char *>(transports.data()),
                  std::streamsize(2 * transports.size()));
          f.close();
          check(bool(f), "transport output");
        }
      }
      std::cout << d << ' ' << layer.size() << ' ' << edges.size() << std::endl;
      next.swap(layer);
      index.clear();
    }
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
