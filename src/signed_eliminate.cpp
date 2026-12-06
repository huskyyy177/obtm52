#include "signed_eliminate.hpp"
int main(int argc, char **argv) {
    try {
        check(argc == 6 || argc == 7, "signed_eliminate COST_BITMAP BUDGET PHYSICAL_SIGN WORKERS OUT");
        int limit = std::stoi(argv[2]), sign = std::stoi(argv[3]), threads = std::stoi(argv[4]);
        check(0 <= limit && limit < 255 && (sign == 0 || sign == 1) && 0 < threads && threads <= 32,
              "parameter range");
        std::ifstream in(argv[1], std::ios::binary);
        std::vector<unsigned char> costs(1u << 23);
        in.read((char *)costs.data(), costs.size());
        check(in && in.peek() == EOF, "cost bitmap length");
        Planes root;
        for (auto &v : root)
            v.resize(words(12));
        unsigned count = 0;
        for (auto h : combinations(23, 12)) {
            bool open = costs[h] > limit;
            count += !open;
            for (auto z : {h, full ^ h}) {
                root[sign ^ 1][z >> 6] |= 1ull << (z & 63);
                if (open)
                    root[sign][z >> 6] |= 1ull << (z & 63);
            }
        }
        std::string mode = argc == 7 ? argv[6] : "all";
        check(mode == "all" || mode == "count" || mode == "one", "unknown output mode");
        bool countOnly = mode == "count";
        U64 first = 0;
        std::atomic<bool> stop = false;
        std::atomic<int> next{0};
        std::mutex mu;
        std::vector<U64> result;
        std::array<U64, 13> tested{}, kept{};
        std::vector<std::thread> pool;
        // Two initial levels give 483 independent tasks. The re-evaluated first
        // contraction is cached privately in each worker handling that first mate.
        for (int t = 0; t < threads; ++t)
            pool.emplace_back([&] {
                Search s;
                s.countOnly = countOnly;
                s.stop = mode == "one" ? &stop : nullptr;
                int old = -1;
                bool valid = false;
                for (;;) {
                    int id = next.fetch_add(1);
                    if (id >= 23 * 21 || stop.load(std::memory_order_relaxed))
                        break;
                    int j = id / 21, k = id % 21;
                    if (old != j) {
                        valid = child(root, s.space[11], 12, j);
                        old = j;
                    }
                    if (!valid)
                        continue;
                    s.mate[23] = j;
                    s.mate[j] = 23;
                    Mask avail = full ^ (1u << 23) ^ (1u << j);
                    s.choose(s.space[11], avail, 11, k);
                }
                std::lock_guard lock(mu);
                if (s.kept[1])
                    first = s.first;
                result.insert(result.end(), s.missed.begin(), s.missed.end());
                for (int i = 1; i <= 11; ++i) {
                    tested[i] += s.tested[i];
                    kept[i] += s.kept[i];
                }
            });
        for (auto &th : pool)
            th.join();
        std::sort(result.begin(), result.end());
        check(std::adjacent_find(result.begin(), result.end()) == result.end(),
              "matching visited twice");
        if (countOnly && kept[1])
            result.push_back(first);
        std::vector<unsigned char> cv(costs.size());
        for (Mask h : combinations(23, 12))
            cv[h] = costs[h] <= limit;
        for (auto r : result)
            check(!hits(unrank(r), cv, sign), "alleged missed matching has a legal hit");
        std::ofstream out(argv[5], std::ios::binary);
        out.write((char *)result.data(), result.size() * sizeof(U64));
        out.close();
        check(bool(out), "output write");
        std::cout << "cuts " << count << " missing " << (mode == "one" ? result.size() : kept[1])
                  << "\n";
        for (int i = 11; i > 0; --i)
            std::cout << i << ' ' << tested[i] << ' ' << kept[i] << '\n';
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
