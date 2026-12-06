// Upper sets of missed physical matchings along a shortest-path diagram.
// An absent table imposes no condition. Intersections are made only after
// transporting every parent into the very same child start frame.
#include "wing_matching.hpp"
#include <atomic>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <thread>
namespace fs = std::filesystem;
using namespace wingmatching;
using Action = std::array<unsigned char, 24>;
using List = std::vector<U64>;
constexpr U64 unknown = ~U64(0);
constexpr U64 bits = (1ull << 40) - 1;
struct Lists {
  std::vector<U64> state;
  List pool;
  bool any(unsigned k) const { return state[k] == unknown; }
  unsigned size(unsigned k) const { return unsigned(state[k] >> 40); }
  const U64 *data(unsigned k) const { return pool.data() + (state[k] & bits); }
  void put(const List &v) {
    check(v.size() < 1u << 23 && pool.size() < bits, "list capacity");
    state.push_back((U64(v.size()) << 40) | pool.size());
    pool.insert(pool.end(), v.begin(), v.end());
  }
};
template <class T> std::vector<T> load(const fs::path &f) {
  auto n = fs::file_size(f);
  check(n % sizeof(T) == 0, "record alignment");
  std::vector<T> v(n / sizeof(T));
  std::ifstream in(f, std::ios::binary);
  in.read(reinterpret_cast<char *>(v.data()), n);
  check(in && in.peek() == EOF, "unreadable table");
  return v;
}
U64 moveRank(U64 r, const Action &g) {
  auto orig = unrank(r);
  Mate image{};
  for (int j = 0; j < 24; ++j)
    image[g[j]] = g[orig[j]];
  return rank(image);
}
Lists readSeed(const fs::path &file, size_t n) {
  std::ifstream f(file);
  Lists rows;
  int id, count;
  while (f >> id >> count) {
    check(id == int(rows.state.size()) && count >= -1, "seed order");
    if (count == -1) {
      rows.state.push_back(unknown);
      continue;
    }
    List a(count);
    for (auto &v : a) {
      f >> v;
      check(f && v < matchings, "missed matching rank");
    }
    check(std::is_sorted(a.begin(), a.end()) &&
              std::adjacent_find(a.begin(), a.end()) == a.end(),
          "seed uniqueness");
    rows.put(a);
  }
  check(f.eof() && rows.state.size() == n, "missing seed");
  return rows;
}
Lists propagate(const Lists &prev, const Lists &direct,
                const std::vector<unsigned> &off,
                const std::vector<unsigned> &parents,
                const std::vector<unsigned short> &turns,
                const std::vector<Action> &pull,
                const std::vector<Action> &push, unsigned workers) {
  check(!off.empty() && off.front() == 0 && off.back() == parents.size() &&
            turns.size() == parents.size(),
        "diagram dimensions");
  const size_t n = off.size() - 1;
  Lists next;
  next.state.resize(n, unknown);
  std::vector<List> arenas(workers);
  std::vector<unsigned char> who(n);
  std::atomic<size_t> pos = 0;
  std::vector<std::thread> ts;
  for (unsigned w = 0; w < workers; ++w)
    ts.emplace_back([&, w] {
      List left;
      auto &arena = arenas[w];
      while (true) {
        size_t start = pos.fetch_add(256);
        if (start >= n)
          break;
        for (size_t i = start; i < std::min(n, start + 256); ++i) {
          unsigned begin = off[i], end = off[i + 1], size = ~0u, best = end;
          if (!direct.state.empty() && !direct.any(i))
            size = direct.size(i);
          for (unsigned j = begin; j < end && size; ++j) {
            unsigned k = parents[j];
            if (!prev.any(k) && prev.size(k) < size) {
              size = prev.size(k);
              best = j;
            }
          }
          if (size == 0) {
            next.state[i] = 0;
            continue;
          }
          if (size == ~0u)
            continue;
          left.clear();
          if (best == end) {
            auto p = direct.data(i);
            left.assign(p, p + size);
          } else {
            auto p = prev.data(parents[best]);
            auto &action = pull[turns[best]];
            for (unsigned l = 0; l < size; ++l)
              left.push_back(moveRank(p[l], action));
          }
          if (best != end && !direct.state.empty() && !direct.any(i)) {
            auto p = direct.data(i);
            std::erase_if(left, [&](U64 v) {
              return !std::binary_search(p, p + direct.size(i), v);
            });
          }
          for (unsigned j = begin; j < end && !left.empty(); ++j) {
            auto k = parents[j];
            if (j == best || prev.any(k))
              continue;
            auto p = prev.data(k);
            const auto &action = push[turns[j]];
            std::erase_if(left, [&](U64 v) {
              return !std::binary_search(p, p + prev.size(k),
                                         moveRank(v, action));
            });
          }
          if (left.empty()) {
            next.state[i] = 0;
            continue;
          }
          std::sort(left.begin(), left.end());
          check(arena.size() < bits, "worker list capacity");
          next.state[i] = (U64(left.size()) << 40) | arena.size();
          who[i] = static_cast<unsigned char>(w);
          arena.insert(arena.end(), left.begin(), left.end());
        }
      }
    });
  for (auto &t : ts)
    t.join();
  std::vector<U64> base(workers);
  for (unsigned w = 0; w < workers; ++w) {
    base[w] = next.pool.size();
    next.pool.insert(next.pool.end(), arenas[w].begin(), arenas[w].end());
    List().swap(arenas[w]);
  }
  check(next.pool.size() < bits, "global list capacity");
  for (size_t i = 0; i < n; ++i)
    if (next.state[i] != unknown && next.size(i))
      next.state[i] += base[who[i]];
  return next;
}
int main(int argc, char **argv) {
  try {
    check(argc == 5, "intersect_dag diagram-directory seeds-directory workers "
                     "output-directory");
    fs::path dag(argv[1]), seeds(argv[2]), out(argv[4]);
    unsigned workers = std::stoul(argv[3]);
    check(workers > 0 && workers <= 32, "worker range");
    fs::create_directories(out);
    auto pull = load<Action>(dag / "wing-pulls.u8"), push = pull;
    check(pull.size() == 48 * 36, "joint group dimensions");
    for (size_t k = 0; k < pull.size(); ++k) {
      unsigned seen = 0;
      for (unsigned j = 0; j < 24; ++j) {
        unsigned y = pull[k][j];
        check(y < 24 && !(seen & (1u << y)), "wing permutation");
        seen |= 1u << y;
        push[k][y] = j;
      }
    }
    Lists current;
    for (int d = 3; d <= 11; ++d) {
      auto name = std::to_string(d);
      size_t n = fs::file_size(dag / (name + ".nodes")) / 16;
      Lists direct;
      auto path = seeds / (name + ".txt");
      if (fs::is_regular_file(path))
        direct = readSeed(path, n);
      if (d == 3) {
        check(direct.state.size() == n, "third sphere missing");
        current = std::move(direct);
      } else {
        auto o = load<unsigned>(dag / (name + ".offsets")),
             p = load<unsigned>(dag / (name + ".parents"));
        auto t = load<unsigned short>(dag / (name + ".turns"));
        check(o.size() == n + 1 && std::is_sorted(o.begin(), o.end()) &&
                  !p.empty() &&
                  *std::max_element(p.begin(), p.end()) <
                      current.state.size() &&
                  *std::max_element(t.begin(), t.end()) < pull.size(),
              "bad graph indices");
        current = propagate(current, direct, o, p, t, pull, push, workers);
      }
      unsigned count = 0, positive = 0;
      std::ofstream flags(out / (name + ".sizes"), std::ios::binary);
      for (unsigned i = 0; i < n; ++i) {
        int q = current.any(i) ? -1 : int(current.size(i));
        count += q == 0;
        positive += q > 0;
        flags.write(reinterpret_cast<const char *>(&q), 4);
      }
      flags.close();
      check(bool(flags), "size output");
      std::cout << d << ' ' << n << ' ' << count << ' ' << positive << ' '
                << current.pool.size() << std::endl;
    }
    // For each finite final row keep its actual exceptions for independent
    // follow-up.
    std::ofstream last(out / "final-lists.txt");
    for (unsigned i = 0; i < current.state.size(); ++i) {
      if (current.any(i) || !current.size(i))
        continue;
      last << i;
      auto p = current.data(i);
      for (unsigned j = 0; j < current.size(i); ++j)
        last << ' ' << p[j];
      last << '\n';
    }
    last.close();
    check(bool(last), "final list output");
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
