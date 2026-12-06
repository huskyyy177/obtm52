// Exact first two signed incidence moments on deterministic cut subfamilies.
// For large spheres a fixed prefix is sufficient for a rigorous lower bound.
#include "geometry.hpp"
#include <atomic>
#include <fstream>
#include <iostream>
#include <mutex>
#include <thread>
#if defined(__GNUC__) && (defined(__x86_64__) || defined(_M_X64))
#pragma GCC target("popcnt")
#endif
using namespace cube;
int main(int argc, char **argv) {
  try {
    check(argc == 5, "prefix_moments cutlist prefix-size workers output");
    size_t cap = std::stoul(argv[2]);
    int workers = std::stoi(argv[3]);
    check(cap > 1 && workers >= 1 && workers <= 32, "range");
    std::ifstream in(argv[1]);
    int i, d;
    Mask h;
    std::vector<std::vector<Mask>> rows(406);
    int last = -1;
    while (in >> i >> h >> d) {
      check(i >= 0 && i < 406 && (last == i || last + 1 == i) && d <= 8 &&
                std::popcount(h) == 12 && half(h, full) == h,
            "physical cut record");
      last = i;
      auto &v = rows[i];
      if (v.size() < cap) {
        check(v.empty() || v.back() < h, "ordered distinct cuts");
        v.push_back(h);
      }
    }
    check(in.eof() && last == 405, "all third-sphere rows");
    std::atomic<unsigned> pos = 0;
    std::vector<std::thread> pool;
    std::mutex mu;
    std::ofstream out(argv[4]);
    for (int w = 0; w < workers; ++w)
      pool.emplace_back([&] {
        while (true) {
          unsigned i = pos.fetch_add(1);
          if (i >= rows.size())
            break;
          auto &v = rows[i];
          std::array<U64, 13> hist{};
          for (size_t u = 0; u < v.size(); ++u) {
            std::array<unsigned, 13> block{};
            for (size_t j = 0; j < u; ++j)
              ++block[std::popcount(v[u] & v[j])];
            for (int q = 0; q < 13; ++q)
              hist[q] += block[q];
          }
          std::lock_guard guard(mu);
          out << i << ' ' << v.size();
          for (auto n : hist)
            out << ' ' << n;
          out << std::endl;
        }
      });
    for (auto &thread : pool)
      thread.join();
    out.close();
    check(bool(out), "output");
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
