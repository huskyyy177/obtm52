// Exact small complements on the third centre sphere. Larger complements are
// marked unknown; a truncated list is never passed to the propagation as exact.
#include "signed_eliminate.hpp"
#include <filesystem>
namespace fs = std::filesystem;
int main(int argc, char **argv) {
  try {
    check(argc == 7,
          "bounded_shell cuts row-map budget limit workers directory");
    std::ifstream source(argv[1]), map(argv[2]);
    int cap = std::stoi(argv[3]), limit = std::stoi(argv[4]),
        workers = std::stoi(argv[5]);
    check(cap >= 1 && cap <= 8 && limit > 0 && workers > 0 && workers <= 32,
          "limits");
    fs::path dir(argv[6]);
    fs::create_directories(dir);
    std::vector<std::pair<int, int>> ids;
    int i, p, cost;
    Mask h;
    while (map >> i >> p)
      ids.emplace_back(i, p);
    check(map.eof() && ids.size() == 406, "sphere row count");
    std::vector<std::vector<Mask>> cuts(ids.size());
    while (source >> i >> h >> cost)
      if (cost <= cap)
        cuts.at(i).push_back(h);
    check(source.eof(), "cut input");
    auto handles = combinations(23, 12);
    Planes base;
    for (auto &v : base)
      v.resize(words(12));
    for (Mask k : handles)
      for (Mask z : {k, full ^ k})
        base[0][z >> 6] |= 1ull << (z & 63);
    base[1] = base[0];
    std::atomic<size_t> cursor = 0;
    std::vector<std::thread> pool;
    for (int w = 0; w < workers; ++w)
      pool.emplace_back([&] {
        while (true) {
          auto k = cursor.fetch_add(1);
          if (k >= ids.size())
            break;
          auto [id, sign] = ids[k];
          Planes root = base;
          for (Mask v : cuts[k])
            for (Mask z : {v, full ^ v})
              root[sign][z >> 6] &= ~(1ull << (z & 63));
          Search search;
          search.listLimit = limit + 1;
          for (int j = 0; j < 23 && search.missed.size() <= size_t(limit); ++j)
            search.choose(root, full, 12, j);
          std::sort(search.missed.begin(), search.missed.end());
          check(std::adjacent_find(search.missed.begin(),
                                   search.missed.end()) == search.missed.end(),
                "duplicate matching");
          auto path = dir / (std::to_string(id) + ".txt");
          std::ofstream out(path);
          bool complete = search.missed.size() <= size_t(limit);
          out << id << ' ' << cuts[k].size() << ' '
              << (complete ? int(search.missed.size()) : -1);
          if (complete)
            for (U64 r : search.missed)
              out << ' ' << r;
          out << '\n';
          out.close();
          check(bool(out), "row write");
        }
      });
    for (auto &th : pool)
      th.join();
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
