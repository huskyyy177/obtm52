// Independently replay all 36 centre moves, retaining the best available
// parent list length. A move bijects signed matchings, so its length bound
// needs no matching transport. Unknown bounds are stored as -1.
#include "phase1_distance.hpp"
#include "return_geometry.hpp"
#include <atomic>
#include <filesystem>
#include <iostream>
#include <thread>
namespace fs = std::filesystem;
using namespace phase1;
using namespace returnsearch;
template <class T> void write(const fs::path &file, const std::vector<T> &v) {
  std::ofstream f(file, std::ios::binary);
  f.write(reinterpret_cast<const char *>(v.data()),
          std::streamsize(sizeof(T) * v.size()));
  f.close();
  check(bool(f), "write");
}
int main(int argc, char **argv) {
  try {
    check(argc == 8, "residual_sizes distance flags geometry partitions output "
                     "seeds-directory workers");
    DistanceTable dt(argv[1]);
    std::ifstream flag(argv[2], std::ios::binary), geo(argv[3]), parts(argv[4]);
    Geometry g(geo, 0, nullptr, 0);
    std::vector<unsigned char> flags(dt.bytes.size());
    for (size_t pos = 0; pos < flags.size();) {
      auto n = std::min(size_t(1u << 24), flags.size() - pos);
      flag.read((char *)flags.data() + pos, n);
      check(bool(flag), "flags");
      pos += n;
    }
    check(flag.peek() == EOF, "flag size");
    fs::path dir(argv[5]), seeds(argv[6]);
    fs::create_directories(dir);
    unsigned workers = std::stoul(argv[7]);
    check(workers > 0 && workers <= 32, "workers");
    std::vector<Centre> layer;
    std::vector<U64> ids;
    std::unordered_map<U64, unsigned> index;
    std::vector<unsigned> roots;
    unsigned i, a, b, c, p, d, w, na, nb, nc, side, first, count, k = 0;
    while (parts >> i >> a >> b >> c >> p >> d >> w >> na >> nb >> nc >> side >>
           first >> count) {
      check(i == k++ && side < 3, "partition index");
      std::array<Mask, 3> axes{a, b, c};
      std::array<unsigned, 3> sizes{na, nb, nc};
      for (int j = 0; j < 3; ++j) {
        unsigned actual = 0;
        Mask x = axes[j], y = half(axes[(j + 1) % 3], full ^ x);
        for (Mask h : dt.codec.cs) {
          Mask bc = y | deposit(h, x);
          U64 id = dt.dense_id(x, bc, p);
          if (((dt.bytes[id / 2] >> (4 * p)) & 15) != 11 ||
              (flags[id / 2] & (1u << (4 * p))))
            continue;
          auto [t, added] = index.emplace(id, unsigned(layer.size()));
          if (added) {
            layer.push_back(pack(x, bc, p));
            ids.push_back(id);
          }
          roots.push_back(t->second);
          ++actual;
        }
        check(actual == sizes[j], "other axis row count disagrees");
      }
    }
    check(parts.eof() && k == 441326 && roots.size() == 4215053,
          "complete source partitions");
    write(dir / "root-rows.u32", roots);
    write(dir / "root-ids.u64", ids);
    std::vector<unsigned char>().swap(flags);
    std::unordered_map<U64, unsigned>().swap(index);
    fs::path cache = dir / "all-centres.u64",
             offsets = dir / "layer-offsets.u64";
    std::vector<Centre> all;
    std::vector<U64> base;
    if (fs::is_regular_file(cache) && fs::is_regular_file(offsets)) {
      std::ifstream f(cache, std::ios::binary), o(offsets, std::ios::binary);
      all.resize(fs::file_size(cache) / 8);
      base.resize(fs::file_size(offsets) / 8);
      f.read(reinterpret_cast<char *>(all.data()), all.size() * 8);
      o.read(reinterpret_cast<char *>(base.data()), base.size() * 8);
      check(f && o && base.size() == 10 && base.front() == 0 &&
                base.back() == all.size() && base[1] == layer.size() &&
                std::equal(layer.begin(), layer.end(), all.begin()),
            "cached diagram");
      std::vector<Centre>().swap(layer);
    } else {
      base = {0};
      all = std::move(layer);
      // Enumerate every vertex on a descending path once. Independent 36-move
      // checks will be performed again when computing the minimum below.
      std::vector<unsigned char> visited((dt.bytes.size() * 2 + 7) / 8);
      for (int level = 11; level > 3; --level) {
        size_t lo = base.back(), hi = all.size();
        base.push_back(hi);
        for (size_t j = lo; j < hi; ++j) {
          auto x = all[j];
          for (int m = 0; m < 36; ++m) {
            auto y = g.advance(x, m);
            U64 id = dt.dense_id(Mask(y >> 25), Mask(y >> 1) & full, y & 1);
            if (((dt.bytes[id / 2] >> (4 * (id & 1))) & 15) != level - 1)
              continue;
            auto &v = visited[id >> 3];
            unsigned b = 1u << (id & 7);
            if (!(v & b)) {
              v |= b;
              all.push_back(y);
            }
          }
        }
        std::cout << "vertices " << level << ' ' << hi - lo << ' '
                  << all.size() - hi << std::endl;
      }
      base.push_back(all.size());
      std::vector<unsigned char>().swap(visited);
      write(cache, all);
      write(offsets, base);
    }
    // An ordered dictionary holds both small complements and larger moment bounds.
    std::vector<unsigned short> sizes(dt.bytes.size() * 2, 65535);
    std::vector<U64> palette;
    std::ifstream values(seeds / "size-values.txt");
    U64 value;
    while (values >> value)
      palette.push_back(value);
    check(values.eof() && !palette.empty() && palette.size() < 65535 &&
              palette.front() == 0 &&
              std::is_sorted(palette.begin(), palette.end()),
          "size dictionary");
    unsigned cap;
    for (int depth = 3; depth <= 11; ++depth) {
      auto q = 11 - depth;
      const U64 lo = base[q], hi = base[q + 1];
      auto filename = seeds / (std::to_string(depth) + ".dense");
      std::ifstream f(filename);
      U64 id;
      if (f) {
        while (f >> id >> cap) {
          check(id < sizes.size() && cap < palette.size() &&
                    ((dt.bytes[id / 2] >> (4 * (id & 1))) & 15) == depth,
                "seed");
          sizes[id] = std::min(sizes[id], (unsigned short)cap);
        }
        check(f.eof(), "seed input");
      }
      std::atomic<U64> cursor = lo;
      std::vector<std::thread> team;
      for (unsigned t = 0; t < workers; ++t)
        team.emplace_back([&] {
          for (;;) {
            auto b = cursor.fetch_add(128);
            if (b >= hi)
              break;
            for (U64 j = b; j < std::min(hi, b + 128); ++j) {
              auto x = all[j];
              U64 i = dt.dense_id(Mask(x >> 25), Mask(x >> 1) & full, x & 1);
              unsigned short best = sizes[i];
              if (depth > 3)
                for (int m = 0; m < 36 && best; ++m) {
                  auto y = g.advance(x, m);
                  U64 k =
                      dt.dense_id(Mask(y >> 25), Mask(y >> 1) & full, y & 1);
                  if (((dt.bytes[k / 2] >> (4 * (k & 1))) & 15) == depth - 1)
                    best = std::min(best, sizes[k]);
                }
              sizes[i] = best;
            }
          }
        });
      for (auto &th : team)
        th.join();
      std::cout << "finished " << depth << std::endl;
    }
    std::vector<std::int64_t> out;
    for (auto id : ids)
      out.push_back(sizes[id] == 65535 ? -1 : std::int64_t(palette[sizes[id]]));
    write(dir / "all-axis.sizes", out);
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
