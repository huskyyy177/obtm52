// A full centre layout fixes three real splits but shares its physical wings.
// The complement of the union of three reachable cut families is tested once.
#include "signed_eliminate.hpp"
#include <filesystem>
#include <map>
namespace fs = std::filesystem;
int main(int argc, char **argv) {
  try {
    check(argc == 6,
          "join_axes work-directory split-triples parity workers output");
    fs::path dir(argv[1]);
    std::ifstream in(argv[2]);
    int sign = std::stoi(argv[3]), workers = std::stoi(argv[4]);
    check((sign == 0 || sign == 1) && workers > 0 && workers <= 32, "range");
    std::vector<std::array<unsigned, 4>> jobs;
    std::map<unsigned, std::vector<U64>> masks;
    std::array<unsigned, 4> q{};
    while (in >> q[0] >> q[1] >> q[2] >> q[3]) {
      check(q[0] == jobs.size(), "unique triple index");
      jobs.push_back(q);
      for (int i = 1; i <= 3; ++i)
        if (!masks.contains(q[i])) {
          auto &a = masks[q[i]];
          a.resize(words(12) / 2);
          std::ifstream f(dir / (std::to_string(q[i]) + ".cuts"),
                          std::ios::binary);
          f.read(reinterpret_cast<char *>(a.data()), a.size() * 8);
          check(f && f.peek() == EOF, "compact physical bitmap");
        }
    }
    check(in.eof() && !jobs.empty(), "split triples");
    Planes base;
    for (auto &a : base)
      a.resize(words(12));
    for (auto h : combinations(23, 12))
      for (Mask z : {h, full ^ h})
        base[0][z >> 6] |= 1ull << (z & 63);
    base[1] = base[0];
    auto reverse = [](U64 v) {
      v = ((v >> 1) & 0x5555555555555555ull) |
          ((v & 0x5555555555555555ull) << 1);
      v = ((v >> 2) & 0x3333333333333333ull) |
          ((v & 0x3333333333333333ull) << 2);
      v = ((v >> 4) & 0x0f0f0f0f0f0f0f0full) |
          ((v & 0x0f0f0f0f0f0f0f0full) << 4);
      v = ((v >> 8) & 0x00ff00ff00ff00ffull) |
          ((v & 0x00ff00ff00ff00ffull) << 8);
      v = ((v >> 16) & 0x0000ffff0000ffffull) |
          ((v & 0x0000ffff0000ffffull) << 16);
      return (v >> 32) | (v << 32);
    };
    std::atomic<unsigned> cursor = 0;
    std::mutex mu;
    std::ofstream out(argv[5]);
    std::vector<std::thread> pool;
    for (int t = 0; t < workers; ++t)
      pool.emplace_back([&] {
        while (true) {
          unsigned j = cursor.fetch_add(1);
          if (j >= jobs.size())
            break;
          auto x = jobs[j];
          Planes root = base;
          unsigned count = 0;
          const auto &a = masks.at(x[1]), &b = masks.at(x[2]),
                     &c = masks.at(x[3]);
          for (size_t k = 0; k < a.size(); ++k) {
            U64 z = a[k] | b[k] | c[k];
            check((z & ~root[sign][k]) == 0, "unbalanced cut");
            count += std::popcount(z);
            root[sign][k] &= ~z;
            root[sign][2 * a.size() - 1 - k] &= ~reverse(z);
          }
          Search tree;
          tree.listLimit = 1;
          for (int k = 0; k < 23 && tree.missed.empty(); ++k)
            tree.choose(root, full, 12, k);
          std::lock_guard guard(mu);
          out << x[0] << ' ' << count << ' ' << tree.missed.size() << ' '
              << (tree.missed.empty() ? 0 : tree.missed[0]) << std::endl;
        }
      });
    for (auto &t : pool)
      t.join();
    out.close();
    check(bool(out), "triple output");
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
