/* Weighted search extension to Rokicki's hcoset. The target fibre is H*a.
   A seed with cost c and representative a*t corresponds to a verified
   four-cube return of cost c. Right outer moves take a*t to gamma in H.
   The same bitmap bit gamma always represents the starting lift gamma^-1*a.
   This file is included after the upstream worker definitions. */
#include <cstdint>
#include <fstream>
#include <stdexcept>
#include <string>
struct BoundarySource {
    int cost, bridge_limit, minimum;
    cubepos start;
    kocsymm quotient;
    permcube permutation;
};

void run_boundary_cover(const char* source_path) {
    std::ifstream input(source_path);
    int total;
    if (!(input >> total) || total < 1) throw std::runtime_error("empty source catalogue");
    std::vector<BoundarySource> sources;
    for (int i = 0; i < total; ++i) {
        int cost, limit;
        std::string encoded;
        if (!(input >> cost >> limit >> encoded) || cost < 0 || limit < 0 || limit > 19)
            throw std::runtime_error("invalid boundary source");
        cubepos start = repcp;
        if (encoded != "I") {
            const char* text = encoded.c_str();
            auto moves = cubepos::parse_moveseq(text);
            if (*text || moves.empty()) throw std::runtime_error("invalid outer effect");
            for (int move : moves) start.move(move);
        }
        // Both pruning coordinates implement cubepos::movepc. The normal
        // cubepos::move representation of a*t must be inverted first.
        cubepos inverse_start;
        start.invert_into(inverse_start);
        kocsymm quotient(inverse_start);
        sources.push_back({cost, limit, phase1prune::lookup(quotient), start, quotient, permcube(inverse_start)});
    }
    std::string trailing;
    if (input >> trailing) throw std::runtime_error("trailing source data");

    // Import explicit paths at the FINAL budget only. The Python caller
    // verifies the full 96-sticker path first. Replay the normal 3x3 setup
    // here as well and check the bit round-trips to its supplied position.
    struct ExplicitBit { int corner, edge; };
    std::vector<ExplicitBit> explicit_bits;
    if (const char* list = getenv("OBTM_EXPLICIT_SETUPS")) {
        std::ifstream words(list);
        if (!words) throw std::runtime_error("unreadable explicit setups");
        std::string text;
        cubepos inv_rep;
        repcp.invert_into(inv_rep);
        while (words >> text) {
            cubepos pos = identity_cube;
            if (text != "I") {
                const char* ptr = text.c_str();
                auto route = cubepos::parse_moveseq(ptr);
                if (*ptr || route.empty()) throw std::runtime_error("bad explicit setup");
                for (int m : route) pos.move(m);
            }
            cubepos delta, decoded, check_position;
            cubepos::mul(pos, inv_rep, delta);
            if (kocsymm(delta) != identity_kc) throw std::runtime_error("explicit setup outside fibre");
            permcube pc(delta);
            pc.set_perm(decoded);
            cubepos::mul(decoded, repcp, check_position);
            if (check_position != pos) throw std::runtime_error("explicit bit failed round trip");
            int corner = (pc.c8_4*FACT4 + pc.ctp)*FACT4 + pc.cbp;
            int edge_perm = (permcube::c12_8[pc.et]*FACT4 + pc.etp)*FACT4 + pc.ebp;
            int edge = (edge_perm >> 1)*FACT4 + permtobit[pc.emp];
            explicit_bits.push_back({corner,edge});
        }
        if (!words.eof()) throw std::runtime_error("incomplete explicit setup file");
    }
    // A prepass propagates all previously certified bits by one H move.
    // It need not retain every old bit. Every propagated bit does admit a
    // physical path at the new cost. Final coverage uses an independent scan.
    for (int budget = 0; budget <= maxdepth; ++budget) {
        global_depth = budget;
        this_level_did_prepass = (budget > 0 && uniq > 0);
        need_count_bits = 1;
        if (this_level_did_prepass) doprepass();
        int active = 0;
        for (const auto& s : sources) {
            const int length = budget - s.cost;
            if (length < s.minimum || length > s.bridge_limit) continue;
            ++active;
            // Use ordinary HTM search depth for the original worker. Omitting
            // prepass-dependent pruning makes each seed search self-contained.
            global_depth = length;
            this_level_did_prepass = 0;
            repkc = s.quotient;
            reppc = s.permutation;
            search_terminated_early = 0;
            search_work_seq = 0;
            std::vector<pthread_t> threads(length < 4 ? 0 : numthreads - 1);
            for (size_t i = 0; i < threads.size(); ++i)
                if (pthread_create(&threads[i], nullptr, do_search_work, &workers[i+1]))
                    throw std::runtime_error("cannot start search worker");
            workers[0].dowork();
            for (auto thread : threads) pthread_join(thread, nullptr);
        }
        if (budget == maxdepth) {
            for (auto b : explicit_bits) {
                unsigned char& value = bitp1[b.corner][b.edge >> 3];
                const unsigned char mask = 1u << (b.edge & 7);
                if ((value & mask) == 0) { value |= mask; ++uniq; }
            }
        }
        long long scanned = 0;
        for (int corner = 0; corner < FACT8; ++corner) {
            const unsigned char* page = bitp1[corner];
            for (int j = 0; j < PAGESIZE; j += 8) {
                uint64_t word;
                static_assert(PAGESIZE % sizeof(word) == 0);
                memcpy(&word, page + j, sizeof(word));
                scanned += __builtin_popcountll(word);
            }
        }
        if (scanned != uniq) throw std::runtime_error("counter and physical bitmap disagree");
        cout << "BOUNDARY " << budget << ' ' << active << ' ' << scanned << ' ' << TARGET-scanned << endl;
        if (budget == maxdepth && getenv("OBTM_PRINT_MARKED")) {
            if (scanned > 50000) throw std::runtime_error("small diagnostic limit");
            for (int corner = 0; corner < FACT8; ++corner) showmarked(corner);
            if (singcount != scanned) throw std::runtime_error("missing positive diagnostics");
        }
        if (budget == maxdepth && singlevel <= budget + 1 && scanned < TARGET) {
            for (int corner = 0; corner < FACT8; ++corner) showunset(corner);
            if (singcount != TARGET - scanned) throw std::runtime_error("missing complement entries");
        }
        if (scanned == TARGET) break;
    }
}

