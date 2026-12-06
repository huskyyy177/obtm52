// Reconstruct the usable physical splits of every residual partition, then
// choose one axis per nonempty partition. Each printed row is in the common
// starting frame of that partition; no transport of a matching is assumed.
#include "phase1_distance.hpp"
#include "return_geometry.hpp"
#include <filesystem>
#include <iostream>
#include <map>
#include <unordered_map>
using namespace phase1;
using namespace returnsearch;
namespace fs = std::filesystem;

template <typename T> std::vector<T> read_vector(const fs::path &path) {
  auto bytes = fs::file_size(path);
  check(bytes % sizeof(T) == 0, "incomplete binary records");
  std::vector<T> values(bytes / sizeof(T));
  std::ifstream stream(path, std::ios::binary);
  for (size_t i = 0; i < values.size();) {
    size_t n = std::min<size_t>(1u << 20, values.size() - i);
    stream.read(reinterpret_cast<char *>(values.data() + i), n * sizeof(T));
    check(bool(stream), "short binary table");
    i += n;
  }
  check(stream.peek() == EOF, "trailing data");
  return values;
}
struct Obligation {
  U64 id;
  Mask a, b, c;
  unsigned sign;
};
struct Totals {
  U64 partitions = 0, splits = 0, layouts = 0;
};
int main(int argc, char **argv) {
  try {
    check(argc == 9, "partition_cover distances flags partitions "
                     "axis-directory designated-zero-dense output-rows "
                     "output-summary physical-cases-to-check");
    DistanceTable table(argv[1]);
    auto flags = read_vector<unsigned char>(argv[2]);
    fs::path dir(argv[4]);
    auto ids = read_vector<U64>(dir / "root-ids.u64");
    auto bounds = read_vector<std::int64_t>(dir / "all-axis.sizes");
    check(ids.size() == bounds.size() && ids.size() == 4210355 &&
              flags.size() == table.bytes.size(),
          "source dimensions");
    std::unordered_map<U64, unsigned> slot;
    slot.reserve(ids.size());
    for (unsigned i = 0; i < ids.size(); ++i)
      check(slot.emplace(ids[i], i).second, "duplicate axis ID");
    // The winner list uses physical representatives selected by the search.
    // Check their IDs separately from those selected by the orbit census.
    std::map<U64, Centre> candidates;
    std::ifstream evidence(argv[8]);
    unsigned key, a0, b0, c0, parity;
    while (evidence >> key >> a0 >> b0 >> c0 >> parity) {
      check(key < ids.size() && parity <= 1 && std::popcount(a0) == 8 &&
                std::popcount(b0) == 8 && std::popcount(c0) == 4 &&
                (a0 & b0) == 0 && (c0 & a0) == c0 &&
                half(b0, full ^ a0) == b0 && half(c0, a0) == c0,
            "malformed word start");
      auto projected = table.dense_id(a0, b0 | c0, parity);
      check(projected == ids[key] &&
                candidates.emplace(projected, pack(a0, b0 | c0, parity)).second,
            "incorrect or repeated candidate ID");
    }
    check(evidence.eof(), "malformed candidate list");
    std::ifstream zeros(argv[5]);
    U64 id;
    while (zeros >> id) {
      auto it = slot.find(id);
      check(it != slot.end(), "designated row outside all-axis diagram");
      bounds[it->second] = 0;
    }
    check(zeros.eof(), "designated zero list");
    std::map<U64, Obligation> selected;
    std::ifstream parts(argv[3]);
    std::ofstream out(argv[6]), summary(argv[7]);
    unsigned i, p, r, w, nfirst, first, nchosen, next = 0;
    std::array<Mask, 3> axes;
    std::array<unsigned, 3> expected;
    std::array<Totals, 12> totals{};
    while (parts >> i >> axes[0] >> axes[1] >> axes[2] >> p >> r >> w >>
           expected[0] >> expected[1] >> expected[2] >> nfirst >> first >>
           nchosen) {
      check(i == next++ && p <= 1 && (r == 10 || r == 11) && w && 48 % w == 0 &&
                nfirst < 3 && nchosen == expected[nfirst],
            "partition input");
      check((axes[0] | axes[1] | axes[2]) == full && axes[0] < axes[1] &&
                axes[1] < axes[2],
            "sorted support slots");
      std::array<std::vector<Obligation>, 3> rows;
      for (int side = 0; side < 3; ++side) {
        Mask a = axes[side], b = half(axes[(side + 1) % 3], full ^ a);
        unsigned encountered = 0;
        for (Mask h : table.codec.cs) {
          Mask c = deposit(h, a);
          U64 k = table.dense_id(a, b | c, p);
          if (((table.bytes[k / 2] >> (4 * p)) & 15) != 11 ||
              ((flags[k / 2] >> (4 * p)) & 1))
            continue;
          ++encountered;
          auto it = slot.find(k);
          check(it != slot.end(), "missing physical root ID");
          if (bounds[it->second] != 0)
            rows[side].push_back({k, a, b, c, p});
        }
        check(encountered == expected[side], "split inventory disagrees");
      }
      auto at = std::min_element(
          rows.begin(), rows.end(),
          [](const auto &a, const auto &b) { return a.size() < b.size(); });
      if (at->empty())
        continue;
      auto &counts = totals[r];
      ++counts.partitions;
      counts.splits += at->size();
      counts.layouts += w * rows[0].size() * rows[1].size() * rows[2].size();
      for (const auto &row : *at)
        selected.try_emplace(row.id, row);
    }
    check(parts.eof() && next == 441326, "incomplete partition cover");
    check(candidates.size() == selected.size(), "wrong number of word starts");
    for (const auto &[key, row] : selected) {
      auto candidate = candidates.find(key);
      check(candidate != candidates.end() &&
                candidate->second == pack(row.a, row.b | row.c, row.sign),
            "word start differs from physical first representative");
      out << key << ' ' << row.a << ' ' << row.b << ' ' << row.c << ' '
          << row.sign << '\n';
    }
    for (unsigned r : {10u, 11u}) {
      const auto &v = totals[r];
      summary << r << ' ' << v.partitions << ' ' << v.splits << ' ' << v.layouts
              << '\n';
    }
    summary << "0 " << selected.size() << '\n';
    out.close();
    summary.close();
    check(out && summary, "coverage output");
  } catch (const std::exception &err) {
    std::cerr << err.what() << '\n';
    return 1;
  }
}
