// Stream physical prefixes into a compact archive. Row labels are filtered
// before parsing moves. A truncated word in an accepted row fails the pack.
#include "geometry.hpp"
#include <charconv>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <unordered_set>
using cube::check;
int main(int argc, char **argv) {
  try {
    check(argc >= 4, "row_archive case-file output-binary word-files...");
    std::ifstream cases(argv[1]);
    std::unordered_set<unsigned> wanted, seen;
    unsigned id, a, b, c, p;
    while (cases >> id >> a >> b >> c >> p)
      check(wanted.insert(id).second, "duplicate case");
    check(cases.eof() && !wanted.empty(), "empty case group");
    std::ofstream out(argv[2], std::ios::binary);
    out.write("4OBROW1\n", 8);
    unsigned long long total = 0;
    for (int arg = 3; arg < argc; ++arg) {
      std::ifstream f(argv[arg]);
      check(bool(f), "missing word file");
      std::string line;
      unsigned last = ~0u;
      bool include = false;
      while (std::getline(f, line)) {
        if (line.empty())
          continue;
        const char *start = line.data(), *end = start + line.size();
        unsigned key;
        auto [pos, ec] = std::from_chars(start, end, key);
        check(ec == std::errc{}, "unreadable row ID");
        if (key != last) {
          if (include)
            out.put(char(255));
          last = key;
          include = wanted.contains(key);
          if (include) {
            check(seen.insert(key).second, "repeated word group");
            out.write(reinterpret_cast<char *>(&key), 4);
          }
        }
        if (!include)
          continue;
        char word[17]{};
        unsigned n = 0;
        while (pos < end) {
          while (pos < end && (*pos == ' ' || *pos == '\r' || *pos == '\t'))
            ++pos;
          if (pos == end)
            break;
          unsigned turn;
          auto result = std::from_chars(pos, end, turn);
          check(result.ec == std::errc{} && turn < 36 && n < 16,
                "invalid physical turn");
          pos = result.ptr;
          word[++n] = char(turn);
        }
        check(n > 0, "empty physical word");
        word[0] = char(n);
        out.write(word, n + 1);
        ++total;
      }
      if (include)
        out.put(char(255));
      check(f.eof(), "error reading word bundle");
    }
    out.close();
    check(out && seen == wanted, "missing word evidence");
    std::cout << seen.size() << ' ' << total << '\n';
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
