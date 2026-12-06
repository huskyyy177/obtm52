// Resolve the actual three named axes of one orbit against the previous
// covering. Report the independent centre distance and its 52-step flag.
#include "phase1_distance.hpp"
#include <iostream>
using namespace phase1;
int main(int argc, char **argv) {
  try {
    check(argc == 5 || argc == 6,
          "orbit_flags distances coverage cases output [bit]");
    const unsigned bit = argc == 6 ? std::stoul(argv[5]) : 0;
    check(bit < 4, "flag budget bit");
    DistanceTable t(argv[1]);
    std::ifstream flags(argv[2], std::ios::binary), in(argv[3]);
    std::ofstream out(argv[4]);
    unsigned id, a, b, c, p;
    while (in >> id >> a >> b >> c >> p) {
      U64 k = t.dense_id(a, b | c, p);
      flags.seekg(k / 2);
      int q = flags.get();
      check(q >= 0, "short flag table");
      out << id << ' ' << t.distance(a, b | c, p) << ' '
          << ((q >> (4 * p + bit)) & 1) << '\n';
    }
    out.close();
    check(in.eof() && out, "case read/write");
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
