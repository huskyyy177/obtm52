// Exhaustive small analogue of the tree, including odd/even remaining pair
// counts and both physical signs. The reference explicitly enumerates every
// signed orientation of each leaf matching. No cut contraction in the oracle.
#include "signed_eliminate.hpp"
#include <functional>
#include <iostream>
#include <random>
int main() {
    try {
        for (int n = 2; n <= 5; ++n)
            for (int sign = 0; sign < 2; ++sign)
                for (int trial = 0; trial < 5; ++trial) {
                    unsigned size = 1u << (2 * n);
                    std::mt19937 gen(1013 * trial + 47 * n + sign);
                    std::vector<unsigned char> hit(size);
                    Planes root;
                    for (auto &v : root)
                        v.resize(words(n));
                    for (unsigned z = 0; z < size; ++z)
                        if (std::popcount(z) == n) {
                            hit[z] = (trial == 4 || (trial > 0 && gen() % 17 < unsigned(trial)));
                            root[sign ^ 1][z >> 6] |= 1ull << (z & 63);
                            if (!hit[z])
                                root[sign][z >> 6] |= 1ull << (z & 63);
                        }
                    Search search;
                    search.countOnly = true;
                    search.recordExample = false;
                    for (int j = 0; j < 2 * n - 1; ++j)
                        search.choose(root, size - 1, n, j);
                    int edges[12][2]{};
                    U64 expected = 0;
                    std::function<void(unsigned, int)> visit = [&](unsigned rest, int d) {
                        if (rest) {
                            unsigned x = std::countr_zero(rest);
                            rest ^= 1u << x;
                            for (unsigned v = rest; v; v &= v - 1) {
                                unsigned y = std::countr_zero(v);
                                edges[d][0] = x;
                                edges[d][1] = y;
                                visit(rest ^ (1u << y), d + 1);
                            }
                            return;
                        }
                        for (int h = 0; h < (1 << n); ++h) {
                            unsigned cut = 0;
                            int order[24]{};
                            for (int i = 0; i < n; ++i) {
                                int flip = (h >> i) & 1;
                                order[i] = edges[i][flip];
                                order[n + i] = edges[i][1 - flip];
                                cut |= 1u << order[i];
                            }
                            int inv = 0;
                            for (int i = 0; i < 2 * n; ++i)
                                for (int j = i + 1; j < 2 * n; ++j)
                                    inv ^= order[i] > order[j];
                            if (inv == sign && hit[cut])
                                return;
                        }
                        ++expected;
                    };
                    visit(size - 1, 0);
                    check(search.kept[1] == expected,
                          "small signed elimination disagrees with brute force");
                }
        std::cout << "40 sign/size/density checks agree\n";
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
