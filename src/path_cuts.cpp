// Constructive upper sets of missed matchings at a fixed physical centre row.
// Every prefix is replayed in old-slot -> new-slot coordinates. Short suffix
// tables are generated separately on the spatial representatives of sphere 3.
#include "phase1_distance.hpp"
#include "return_geometry.hpp"
#include "signed_eliminate.hpp"
#include <filesystem>
#include <sstream>
using namespace phase1;
using namespace returnsearch;
namespace fs = std::filesystem;
struct Row {
  unsigned id;
  Mask a, b, c;
  unsigned sign;
};
struct Suffix {
  Perm frame;
  unsigned index;
};
struct Tail {
  Geometry geom;
  std::unordered_map<Centre, Suffix> shell;
  std::array<std::array<std::vector<Mask>, 9>, 406> cuts;
  std::array<Perm, 36> pull;
  Planes balanced;
  Tail(std::istream &geo, const char *frames, const char *data, int maxTail)
      : geom(geo, 0, nullptr, 0) {
    for (int m = 0; m < 36; ++m)
      for (int j = 0; j < 24; ++j)
        pull[m][std::countr_zero(geom.wings[m](1u << j))] = j;
    std::ifstream tr(frames);
    unsigned id, rep, p;
    Mask a, b, c;
    while (tr >> id >> a >> b >> c >> p >> rep) {
      Suffix s{};
      s.index = rep;
      for (int &v : s.frame)
        tr >> v;
      check(tr && rep < cuts.size() && id == shell.size() &&
                shell.emplace(pack(a, b | c, p), s).second,
            "shell frame");
    }
    check(tr.eof() && shell.size() == 14568, "third sphere size");
    std::ifstream f(data);
    int d;
    Mask h;
    while (f >> rep >> h >> d) {
      check(rep < cuts.size() && 0 <= d && d <= 8 && half(h, full) == h,
            "suffix record");
      for (int k = d; k <= maxTail; ++k)
        cuts[rep][k].push_back(h);
    }
    check(f.eof(), "short cuts");
    for (auto &v : balanced)
      v.resize(words(12));
    for (Mask k : combinations(23, 12))
      for (Mask z : {k, full ^ k})
        balanced[0][z >> 6] |= 1ull << (z & 63);
    balanced[1] = balanced[0];
  }
};
struct Job {
  const Tail &tail;
  const DistanceTable *dt;
  Planes residual;
  Row row{};
  std::vector<int> path;
  unsigned inserted = 0, visited = 0;
  int budget, maxTail, cap;
  size_t target;
  std::ofstream *bundle = nullptr;
  const std::unordered_map<unsigned, std::vector<std::vector<int>>> *packed =
      nullptr;
  std::ostream *log;
  std::unordered_map<U64, std::array<Mask, 1024>> orientationCache;
  std::array<std::vector<U64>, 2> suggestions;
  std::ostream *rejectionLog = nullptr;
  const std::array<Mask, 1024> &legalMasks(U64 r) {
    auto [it, fresh] = orientationCache.try_emplace(2 * r + row.sign);
    if (fresh) {
      auto mate = unrank(r);
      std::array<unsigned, 24> order{};
      std::array<Mask, 12> edge{};
      Mask h = 0;
      int k = 0;
      for (unsigned x = 0; x < 24; ++x)
        if (x < mate[x]) {
          order[k] = x;
          order[k + 12] = mate[x];
          edge[k++] = (1u << x) | (1u << mate[x]);
          h |= 1u << x;
        }
      if (sign(order) != int(row.sign))
        h ^= edge[10];
      for (unsigned i = 0; i < 1024; ++i) {
        if (i)
          h ^= edge[std::countr_zero(i)] ^ edge[10];
        it->second[i] = half(h, full);
      }
    }
    return it->second;
  }
  bool missed(U64 r) {
    for (Mask h : legalMasks(r))
      if (!(residual[row.sign][h >> 6] & (1ull << (h & 63))))
        return false;
    return true;
  }

  bool use(Centre x, const Perm &back) {
    auto it = tail.shell.find(x);
    if (it == tail.shell.end())
      return false;
    ++visited;
    int t = std::min(maxTail, budget - int(path.size()));
    if (t < 3)
      return true;
    const auto &g = it->second;
    const auto &cuts = tail.cuts[g.index][t];
    if (cuts.empty())
      return true;
    Perm perm;
    for (int i = 0; i < 24; ++i)
      perm[i] = back[g.frame[i]];
    Lut act(perm);
    unsigned before = inserted;
    auto &plane = residual[row.sign];
    for (Mask h : cuts) {
      Mask z = half(act(h), full);
      U64 bit = 1ull << (z & 63);
      if (plane[z >> 6] & bit) {
        plane[z >> 6] ^= bit;
        z ^= full;
        plane[z >> 6] ^= 1ull << (z & 63);
        ++inserted;
      }
    }
    if (inserted > before && log) {
      if (bundle)
        *log << row.id << ' ';
      for (int m : path)
        *log << m << ' ';
      *log << '\n';
    }
    return true;
  }
  Perm compose(const Perm &back, int m) const {
    Perm nxt;
    for (int j = 0; j < 24; ++j)
      nxt[j] = back[tail.pull[m][j]];
    return nxt;
  }
  void find(Centre x, const Perm &back, int left, int prev) {
    if (visited >= unsigned(cap) || inserted >= target)
      return;
    if (!left) {
      use(x, back);
      return;
    }
    int rotation = int((x ^ (x >> 23) ^ (x >> 13)) % 27);
    for (int k = 0; k < 27 && visited < unsigned(cap) && inserted < target;
         ++k) {
      int m = (k * 7 + rotation) % 27, f = m / 3;
      if (prev >= 0 && f % 3 == prev % 3 && f <= prev)
        continue;
      auto y = tail.geom.advance(x, m);
      if (dt->distance(Mask(y >> 25), Mask(y >> 1) & full, y & 1) >
          unsigned(left + 2))
        continue;
      path.push_back(m);
      find(y, compose(back, m), left - 1, f);
      path.pop_back();
    }
  }
  void solve(Row r, int detour, const fs::path &where, const fs::path &given,
             int listLimit, std::ostream &summary, std::mutex &mu) {
    row = r;
    residual = tail.balanced;
    visited = inserted = 0;
    path.clear();
    Perm identity{};
    for (int j = 0; j < 24; ++j)
      identity[j] = j;
    auto x = pack(r.a, r.b | r.c, r.sign);
    auto name = std::to_string(r.id) + ".words";
    std::ofstream witness;
    if (dt) {
      if (bundle)
        log = bundle;
      else {
        witness.open(where / name);
        log = &witness;
      }
      int d = dt->distance(r.a, r.b | r.c, r.sign);
      for (int n = d - 3; n <= d - 3 + detour && n + 3 <= budget &&
                          visited < unsigned(cap) && inserted < target;
           ++n)
        find(x, identity, n, -1);
      if (!bundle) {
        witness.close();
        check(bool(witness), "word output");
      }
    } else {
      log = nullptr;
      auto replay = [&](const std::vector<int> &w) {
        Perm back = identity;
        auto y = x;
        path = w;
        for (int m : path) {
          check(m >= 0 && m < 36, "invalid physical turn");
          back = compose(back, m);
          y = tail.geom.advance(y, m);
        }
        check(path.size() + 3 <= unsigned(budget) && use(y, back),
              "word length or physical endpoint");
      };
      if (packed) {
        auto it = packed->find(row.id);
        check(it != packed->end(), "missing packed row");
        for (const auto &w : it->second)
          replay(w);
      } else {
        std::ifstream input(given / name);
        std::string s;
        check(bool(input), "missing witness file");
        while (std::getline(input, s)) {
          std::istringstream line(s);
          int m;
          std::vector<int> w;
          while (line >> m)
            w.push_back(m);
          check(line.eof(), "unreadable physical word");
          replay(w);
        }
        check(input.eof(), "witness read");
      }
    }
    if (std::getenv("CUBE_SAVE_CUT_BITS")) {
      std::ofstream bitmap(where / (std::to_string(row.id) + ".cuts"),
                           std::ios::binary);
      std::vector<U64> valid(words(12) / 2);
      for (size_t i = 0; i < valid.size(); ++i)
        valid[i] = tail.balanced[row.sign][i] & ~residual[row.sign][i];
      bitmap.write(reinterpret_cast<const char *>(valid.data()),
                   valid.size() * 8);
      bitmap.close();
      check(bool(bitmap), "physical cut bit output");
    }
    if (rejectionLog && listLimit == 0) {
      for (auto rank : suggestions[row.sign])
        if (missed(rank)) {
          *rejectionLog << row.id << ' ' << rank << '\n';
          std::lock_guard guard(mu);
          summary << row.id << ' ' << inserted << " -1" << std::endl;
          return;
        }
    }
    // Complementary cuts share a handle. Each physical matching has exactly
    // 1,024 admissible handles at the recorded sign. A smaller complement
    // cannot contain them all. More sparse word families use the exact tree.
    if (1352078u - inserted < 1024) {
      std::lock_guard lock(mu);
      summary << row.id << ' ' << inserted << " 0" << std::endl;
      return;
    }
    // The word collector and verifier use different elimination orders on
    // request. Reversing 24 slots has 276 inversions and preserves the sign.
    bool reverseOrder = std::getenv("CUBE_REVERSE_MATCH_ORDER") != nullptr;
    if (reverseOrder) {
      check(listLimit == 0,
            "reverse order currently certifies full fibres only");
      Perm reverse{};
      for (int j = 0; j < 24; ++j)
        reverse[j] = 23 - j;
      Lut swap(reverse);
      Planes reordered = tail.balanced;
      const auto &balanced = tail.balanced[row.sign];
      auto &remaining = reordered[row.sign];
      for (unsigned k = 0; k < balanced.size() / 2; ++k) {
        U64 covered = balanced[k] & ~residual[row.sign][k];
        while (covered) {
          Mask h = swap((k << 6) + std::countr_zero(covered));
          remaining[h >> 6] &= ~(1ull << (h & 63));
          h ^= full;
          remaining[h >> 6] &= ~(1ull << (h & 63));
          covered &= covered - 1;
        }
      }
      residual = std::move(reordered);
    }
    Search tree;
    tree.listLimit = listLimit + 1;
    for (int j = 0; j < 23 && tree.missed.size() <= size_t(listLimit); ++j)
      tree.choose(residual, full, 12, j);
    auto &ranks = tree.missed;
    if (reverseOrder) {
      for (auto &rankValue : ranks) {
        auto reversed = unrank(rankValue);
        Mate original{};
        for (unsigned j = 0; j < 24; ++j)
          original[23 - j] = 23 - reversed[j];
        rankValue = rank(original);
      }
    }
    std::sort(ranks.begin(), ranks.end());
    bool complete = ranks.size() <= size_t(listLimit);
    if (rejectionLog && !complete) {
      check(!std::getenv("CUBE_REVERSE_MATCH_ORDER") && missed(ranks.front()),
            "incorrect negative witness");
      *rejectionLog << row.id << ' ' << ranks.front() << '\n';
    }
    std::lock_guard lock(mu);
    summary << row.id << ' ' << inserted << ' '
            << (complete ? int(ranks.size()) : -1);
    if (complete)
      for (U64 z : ranks)
        summary << ' ' << z;
    summary << std::endl;
  }
};
int main(int argc, char **argv) {
  try {
    check(argc == 14 || argc == 15,
          "path_cuts distance-or-dash geometry transports suffixes cases "
          "budget max-tail cap detour target-cuts list-limit workers directory "
          "[input-words]");
    int budget = std::stoi(argv[6]), t = std::stoi(argv[7]),
        cap = std::stoi(argv[8]), extra = std::stoi(argv[9]),
        tgt = std::stoi(argv[10]), list = std::stoi(argv[11]),
        workers = std::stoi(argv[12]);
    check(t >= 3 && t <= 8 && budget >= t && budget <= 17 && extra >= 0 &&
              extra <= 3 && cap > 0 && list >= 0 && workers >= 1 &&
              workers <= 32,
          "range");
    std::unique_ptr<DistanceTable> dt;
    if (std::string(argv[1]) != "-")
      dt = std::make_unique<DistanceTable>(argv[1]);
    check(bool(dt) == (argc == 14), "replay argument");
    std::ifstream geo(argv[2]), input(argv[5]);
    Tail tail(geo, argv[3], argv[4], t);
    std::vector<Row> rows;
    std::set<unsigned> ids;
    Row r;
    while (input >> r.id >> r.a >> r.b >> r.c >> r.sign) {
      check(r.sign <= 1 && ids.insert(r.id).second, "case ID");
      rows.push_back(r);
    }
    check(input.eof() && !rows.empty(), "cases");
    fs::path dir(argv[13]);
    fs::create_directories(dir);
    std::ofstream summary(dir / "results.txt");
    std::mutex mu;
    bool packedInput = argc == 15 && fs::is_regular_file(argv[14]);
    auto runBatch =
        [&](const std::vector<Row> &batch,
            const std::unordered_map<unsigned, std::vector<std::vector<int>>>
                *words) {
          std::atomic<size_t> next = 0;
          std::vector<std::thread> pool;
          for (int w = 0; w < workers; ++w)
            pool.emplace_back([&, w] {
              Job job{tail,  dt.get(), {}, {},  {},          0,
                      0,     budget,   t,  cap, size_t(tgt), nullptr,
                      words, nullptr,  {}, {},  nullptr};
              std::ofstream pack, misses;
              if (dt && std::getenv("CUBE_REJECTION_RANKS")) {
                std::ifstream candidates(std::getenv("CUBE_REJECTION_RANKS"));
                unsigned sg;
                U64 rank;
                while (candidates >> sg >> rank) {
                  check(sg <= 1 && rank < matchings, "suggested matching");
                  job.suggestions[sg].push_back(rank);
                }
                check(candidates.eof(), "matching suggestions");
                misses.open(dir / ("misses-" + std::to_string(w) + ".txt"));
                job.rejectionLog = &misses;
              }
              if (dt && std::getenv("CUBE_PACK_PREFIXES")) {
                pack.open(dir / ("prefixes-" + std::to_string(w) + ".txt"));
                job.bundle = &pack;
              }
              while (true) {
                auto i = next.fetch_add(1);
                if (i >= batch.size())
                  break;
                job.solve(batch[i], extra, dir, argc == 15 ? argv[14] : "",
                          list, summary, mu);
              }
            });
          for (auto &th : pool)
            th.join();
        };
    if (!packedInput)
      runBatch(rows, nullptr);
    else {
      std::unordered_map<unsigned, Row> cases;
      for (auto r : rows)
        cases.emplace(r.id, r);
      std::set<unsigned> seen;
      std::vector<Row> active;
      std::unordered_map<unsigned, std::vector<std::vector<int>>> chunk;
      std::ifstream f(argv[14], std::ios::binary);
      char header[8]{};
      f.read(header, sizeof(header));
      bool compact = f && std::string(header, sizeof(header)) == "4OBROW1\n";
      if (!compact) {
        f.clear();
        f.seekg(0);
      }
      if (compact) {
        while (f.peek() != EOF) {
          unsigned id;
          f.read(reinterpret_cast<char *>(&id), sizeof(id));
          check(f && cases.contains(id) && seen.insert(id).second,
                "unexpected physical row in binary certificate");
          active.push_back(cases.at(id));
          auto &given = chunk[id];
          while (true) {
            int n = f.get();
            if (n == 255)
              break;
            check(n > 0 && n <= budget - 3, "invalid binary prefix length");
            auto &word = given.emplace_back();
            for (int j = 0; j < n; ++j) {
              int m = f.get();
              check(m >= 0 && m < 36, "invalid binary physical generator");
              word.push_back(m);
            }
          }
          check(!given.empty(), "empty binary route family");
          if (active.size() >= size_t(workers)) {
            runBatch(active, &chunk);
            active.clear();
            chunk.clear();
          }
        }
      } else {
        std::string line;
        unsigned current = ~0u;
        while (std::getline(f, line)) {
          std::istringstream input(line);
          unsigned id;
          int m;
          input >> id;
          check(input && cases.contains(id), "packed word row ID");
          if (id != current) {
            if (active.size() >= size_t(workers)) {
              runBatch(active, &chunk);
              active.clear();
              chunk.clear();
            }
            check(seen.insert(id).second, "non-contiguous packed row");
            active.push_back(cases.at(id));
            current = id;
          }
          auto &w = chunk[id].emplace_back();
          while (input >> m)
            w.push_back(m);
          check(input.eof(), "packed word");
        }
      }
      if (!active.empty())
        runBatch(active, &chunk);
      check(f.eof() && seen == ids, "packed row coverage");
    }
    summary.close();
    check(bool(summary), "result write");
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
