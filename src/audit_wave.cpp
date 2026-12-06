// Audit positive centre flags against physical slots on a deterministic subset
// of dense IDs. The full GPU pass tests all rows. This second implementation
// recomputes the one-turn witnesses from a separately decoded state.
#include "phase1_distance.hpp"
#include "return_geometry.hpp"
#include <iostream>
using namespace phase1;
using namespace returnsearch;
int main(int argc, char **argv) {
  try {
    check(argc == 7, "audit_wave distances geometry flags-before flags-after "
                     "decoded-sample bit");
    DistanceTable dt(argv[1]);
    std::ifstream geometry(argv[2]), before(argv[3], std::ios::binary),
        after(argv[4], std::ios::binary), cases(argv[5]);
    Geometry g(geometry, 0, nullptr, 0);
    int bit = std::stoi(argv[6]);
    check(bit == 1 || bit == 2, "budget bit");
    auto read = [&](std::ifstream &f, U64 id, int shift) {
      f.seekg(id / 2);
      int v = f.get();
      check(v != EOF, "short flag input");
      return (v >> (4 * (id % 2) + shift)) & 1;
    };
    unsigned a, b, c, p, rows = 0, fresh = 0;
    U64 id;
    while (cases >> id >> a >> b >> c >> p) {
      check(dt.dense_id(a, b | c, p) == id, "independent decoded sample");
      auto x = pack(a, b | c, p);
      int previous = read(before, id, bit), witness = previous;
      if (!previous && dt.distance(a, b | c, p) <= 13 - unsigned(bit))
        for (int m = 0; m < 36 && !witness; ++m) {
          auto z = g.advance(x, m);
          witness = read(bit == 1 ? after : before,
                         dt.dense_id(Mask(z >> 25), Mask(z >> 1) & full, z & 1),
                         bit + 1);
        }
      check(read(after, id, bit) == witness, "physical flag neighbor mismatch");
      ++rows;
      fresh += witness && !previous;
    }
    check(cases.eof() && rows, "empty samples");
    std::cout << rows << ' ' << fresh << '\n';
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
