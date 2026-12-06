#pragma once
// Exact enumeration of missed signed perfect matchings by eliminating one
// physical pair at a time. Two residual bit planes index oriented cuts; no
// independence, random choices or unproved matching-support heuristic.
#include "wing_matching.hpp"
#include <atomic>
#include <fstream>
#include <iostream>
#include <memory>
#include <mutex>
#include <thread>
#if defined(__GNUC__) && (defined(__x86_64__) || defined(_M_X64))
#include <immintrin.h>
#pragma GCC push_options
#pragma GCC target("bmi2,popcnt")
#endif
using namespace wingmatching;
using Planes = std::array<std::vector<U64>, 2>;
namespace {
constexpr U64 lowMask(int bit) {
    U64 m = 0;
    for (int i = 0; i < 64; ++i)
        if (!(i & (1 << bit)))
            m |= 1ull << i;
    return m;
}
constexpr std::array<U64, 6> masks{lowMask(0), lowMask(1), lowMask(2),
                                   lowMask(3), lowMask(4), lowMask(5)};
inline U64 take(U64 x, U64 m) {
#if defined(__GNUC__) && (defined(__x86_64__) || defined(_M_X64))
    return _pext_u64(x, m);
#else
    U64 out = 0, b = 1;
    for (; m; m &= m - 1, b <<= 1)
        if (x & (m & -m))
            out |= b;
    return out;
#endif
}
int words(int n) { return std::max(1, (1 << (2 * n)) / 64); }
// x is the highest slot and y is compact slot j. Both orientations of the
// new pair must pass. Number the remaining slots in increasing order.
bool child(const Planes &src, Planes &dst, int n, int j) {
    // For an oriented transversal the sign is that of its chosen positions
    // followed by the unchosen ones, in the same pair order. Put the deleted
    // pair last in both halves. Interleaving its chosen point with the second
    // list crosses n-1 entries. With x=2n-1 selected, [remaining,x,y]
    // has sign j+1. Altogether the parity increment is j+n modulo two.
    const int m = n - 1, N = words(m), halfW = words(n) / 2, e = (j + n) & 1;
    unsigned cnt0 = 0, cnt1 = 0;
    U64 *restrict0 = dst[0].data();
    U64 *restrict1 = dst[1].data();
    const U64 *a = src[e].data();
    const U64 *b = src[e ^ 1].data();
    if (n <= 3) { // small planes fit into one machine word, even before deleting x
        const unsigned half = 1u << (2 * n - 1);
        const U64 lo = masks[j] & ((1ull << half) - 1), hi = (lo << (1 << j));
        restrict0[0] = take(a[0] >> half, lo) & take(b[0], hi);
        restrict1[0] = take(b[0] >> half, lo) & take(a[0], hi);
        cnt0 = std::popcount(restrict0[0]);
        cnt1 = std::popcount(restrict1[0]);
    } else if (j >= 6) {
        const int stride = 1 << (j - 6);
        for (int i = 0; i < N; ++i) {
            int u = i + (i & -stride);
            U64 A = a[halfW + u] & b[u + stride], B = b[halfW + u] & a[u + stride];
            restrict0[i] = A;
            restrict1[i] = B;
            cnt0 += std::popcount(A);
            cnt1 += std::popcount(B);
        }
    } else {
        const U64 low = masks[j], high = ~low;
        auto merge = [&](unsigned u) {
            U64 aa = take(a[halfW + u], low) & take(b[u], high),
                bb = take(b[halfW + u], low) & take(a[u], high);
            return std::pair<U64, U64>{aa, bb};
        };
        for (int i = 0; i < N; ++i) {
            auto [a0, b0] = merge(2 * i);
            auto [a1, b1] = merge(2 * i + 1);
            U64 A = a0 | (a1 << 32), B = b0 | (b1 << 32);
            restrict0[i] = A;
            restrict1[i] = B;
            cnt0 += std::popcount(A);
            cnt1 += std::popcount(B);
        }
    }
    if (m == 0)
        return restrict0[0] & 1;
    const unsigned threshold = 1u << (m - 1);
    return cnt0 >= threshold && cnt1 >= threshold;
}
struct Search {
    std::array<Planes, 12> space;
    Mate mate{};
    size_t listLimit = 0; // Stop after this many distinct missed matchings, or exhaust the tree.
    bool countOnly = false;
    bool recordExample = true;
    std::atomic<bool> *stop = nullptr;
    U64 first = 0;
    std::array<U64, 13> tested{}, kept{};
    std::vector<U64> missed;
    Search() {
        for (int n = 0; n < 12; ++n)
            for (auto &v : space[n])
                v.resize(words(n));
    }
    void choose(const Planes &p, Mask available, int n, int j) {
        if ((listLimit && missed.size() >= listLimit) || (stop && stop->load(std::memory_order_relaxed)))
            return;
        ++tested[n];
        auto &dest = space[n - 1];
        if (!child(p, dest, n, j))
            return;
        ++kept[n];
        unsigned x = 31 - std::countl_zero(available);
        Mask rest = available ^ (1u << x), v = rest;
        for (int i = 0; i < j; ++i)
            v &= v - 1;
        unsigned y = std::countr_zero(v);
        mate[x] = y;
        mate[y] = x;
        if (n == 1) {
            if (stop && stop->exchange(true))
                return;
            if (!countOnly || (recordExample && kept[1] == 1)) {
                auto r = rank(mate);
                if (kept[1] == 1)
                    first = r;
                if (!countOnly)
                    missed.push_back(r);
            }
            return;
        }
        unsigned rr = rest ^ (1u << y);
        for (int k = 0; k < 2 * n - 3; ++k)
            choose(dest, rr, n - 1, k);
    }
};
} // namespace

#if defined(__GNUC__) && (defined(__x86_64__) || defined(_M_X64))
#pragma GCC pop_options
#endif
