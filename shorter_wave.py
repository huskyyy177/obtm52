"""Reuse uniform rows from the 52-move predecessor diagram at budgets 49--51.

A bit certifies a physical reduction budget for every completion of a row.
An entry certificate, a mixed-stage certificate, or one actual turn to a
cheaper certified row can establish it. The census uses all three colour axes.
"""

import argparse
import os
import subprocess
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from math import comb

import numpy as np

from coarse_frontier import D as COARSE
from coarse_frontier import count_all
from entrance_shells import lines
from partition_cover import (
    DIST,
    HERE,
    REPORT,
    combine_outer_tails,
    prior,
    read_and_validate,
    reference_text_sha,
    sha,
)
from research import phase2 as p
from research.seed_wave import LOGICAL, sources
from residual_paths import DAG, WORK, direct_budgets
from run import ROOT, binary, read_json, write_json

PLACE = HERE / "lower-wave"
OUTPUT = ROOT / "results/shorter_wave.json"
KERNEL = r"""
extern "C" __global__ void grow_short(const DeviceBlock* blocks,const uint64_t* offsets,
 const uint64_t* words,const uint32_t* prefix,const uint16_t* ab,const uint8_t* ac,
 const DeviceTransition* trans,const uint8_t* in,uint8_t* out,const uint8_t* ds,
 uint64_t start,uint64_t end,int bit,unsigned* errors){
 uint64_t i=start+uint64_t(blockDim.x)*blockIdx.x+threadIdx.x;
 if(i>=end)return;
 unsigned flag=in[i], depth=ds[i], draw=(1u<<bit), both=draw|(draw<<4);
 unsigned wanted=both&~flag;
 for(int p=0;p<2;++p)if(((depth>>(4*p))&15)>13-bit)wanted&=~(draw<<(4*p));
 if(wanted){
   DeviceIndexView idx{blocks,offsets,words,prefix,ab,ac,trans};uint16_t b;uint32_t q;bool valid=true;
   device_decode_center(idx,i,&b,&q,&valid);
   for(int m=0;m<36 && (flag&wanted)!=wanted;++m){
     uint64_t k;uint8_t t;device_child_center(idx,b,q,m,&k,&t,&valid);
     if(!valid){atomicAdd(errors,1);return;}
     unsigned z=in[k]; if(t)z=((z>>4)|(z<<4))&255;
     flag|=(z>>1)&wanted;
   }
 }
 out[i]=flag;
}"""


def direct_flags():
    cert = read_and_validate()
    old = prior()
    folder = DAG / "replay-certificate"
    p.require(sha(folder / "11.sizes") == old["final_sizes_sha256"], "predecessor run")
    base = np.fromfile(WORK / "combined.u8", "u1")
    raw = np.memmap(DIST, "u1", mode="r", offset=208)
    p.require(base.size == raw.size == 3451245855, "global flags shape")
    hist = {}

    def add(ids, cost):
        ids = np.array(ids, dtype="u8")
        p.require(13 <= cost <= 16, "flag price")
        bit = (1 << (17 - cost)) - 1
        np.bitwise_or.at(base, ids // 2, (bit << (4 * (ids % 2))).astype("u1"))

    for d in range(3, 11):
        sizes = np.fromfile(folder / f"{d}.sizes", "<i4")
        nodes = np.memmap(DAG / f"{d}.nodes", "<u8", mode="r").reshape(-1, 2)
        ids = nodes[sizes == 0, 1]
        hist[d] = len(ids)
        p.require(
            np.all(((raw[ids // 2] >> (4 * (ids % 2))) & 15) == d),
            "wrong layer for zero complement",
        )
        add(ids, max(13, d + 5))
    roots = np.fromfile(DAG / "roots.u32", "<u4")
    nodes = np.memmap(DAG / "11.nodes", "<u8", mode="r").reshape(-1, 2)
    direct = direct_budgets(old["families"])
    for cost in (13, 14, 15):
        add([int(nodes[roots[i], 1]) for i, c in direct.items() if c == cost], cost)
    physical = np.fromfile(WORK.parent / "all-axis/root-ids.u64", "<u8")
    for k, cost in (("trial14", 14), ("trial15", 15)):
        add(physical[[r[0] for r in cert["families"][k]]], cost)
    far = np.loadtxt(ROOT / "data/all_l12.tsv", skiprows=1, dtype="u8")[:, 0]
    p.require(
        cert["report"]["distinct_far15"] == len(far) == 17470, "far layer not complete"
    )
    add(far, 15)
    return base, raw, hist


def physical_audit():
    """Check both GPU propagation steps with the independently decoded cubies."""
    from entrance_shells import emit
    from partition_cover import GEO

    base, _, _ = direct_flags()
    path = PLACE / "direct.u8"
    base.tofile(path)
    flags = PLACE / "flags.u8"
    end = np.memmap(flags, dtype="u1", mode="r")
    rows = {}
    for bit in (1, 2):
        ids = set(map(int, np.linspace(0, 2 * len(base) - 1, 512, dtype="u8")))
        # Include changed and unchanged examples throughout the dense space.
        for lo in np.linspace(0, len(base) - 32768, 256, dtype="i8"):
            raw = base[lo : lo + 32768]
            out = end[lo : lo + 32768]
            for sign in (0, 1):
                mask = 1 << (4 * sign + bit)
                change = np.flatnonzero((raw & mask) != (out & mask))
                for x in change[:4]:
                    ids.add(2 * (int(lo) + int(x)) + sign)
        seeds = PLACE / f"sample-{bit}.txt"
        decoded = PLACE / f"sample-{bit}-physical.txt"
        emit(seeds, ((x,) for x in sorted(ids)))
        subprocess.run([binary("phase1_decode"), seeds, decoded], check=True)
        output = subprocess.check_output(
            [binary("audit_wave"), DIST, GEO, path, flags, decoded, str(bit)], text=True
        )
        n, fresh = map(int, output.split())
        p.require(n == len(ids) and fresh > 0, "independent physical sample size")
        rows[str(bit)] = {"checked": n, "new_positive": fresh}
    return rows


def compute():
    import cupy as cp

    PLACE.mkdir(exist_ok=True, parents=True)
    base, raw, hist = direct_flags()
    _, dev = sources()
    p.require(sha(WORK / "index-logical.bin") == LOGICAL, "GPU physical index")
    mod = cp.RawModule(code=dev + KERNEL, options=("-std=c++17",))
    grow = mod.get_function("grow_short")
    choose = np.array(
        [[comb(n, k) if k <= n else 0 for k in range(25)] for n in range(25)], "u4"
    )
    mod.get_global("d_choose").copy_from_host(choose.ctypes.data, choose.nbytes)
    error = cp.zeros(1, "u4")
    bits = cp.asarray(base)
    nxt = cp.empty_like(bits)
    ds = cp.asarray(raw)
    index = [
        cp.asarray(np.fromfile(WORK / n, "u1"))
        for n in ("blocks", "offsets", "words", "prefix", "ab", "ac", "trans")
    ]
    # Cost 13 seeds transfer to cost 14. Cost 14 then transfers to cost 15.
    for bit in (2, 1):
        for lo in range(0, len(base), 1 << 21):
            hi = min(len(base), lo + (1 << 21))
            grow(
                ((hi - lo + 255) // 256,),
                (256,),
                (
                    *index,
                    bits,
                    nxt,
                    ds,
                    np.uint64(lo),
                    np.uint64(hi),
                    np.int32(bit),
                    error,
                ),
            )
        cp.cuda.Stream.null.synchronize()
        p.require(int(error[0]) == 0, "invalid neighbor in joint index")
        bits, nxt = nxt, bits
        print("finished one-move propagation at whole budget", 52 - bit, flush=True)
    flags = PLACE / "flags.u8"
    bits.get(out=base)
    base.tofile(flags)
    del bits, nxt, ds, index, base
    exe = binary("coarse_census")

    def census(bit):
        with (PLACE / f"census{52 - bit}.txt").open("w") as out:
            subprocess.run([exe, DIST, flags, str(bit)], stdout=out, check=True)

    with ThreadPoolExecutor(2) as pool:
        list(pool.map(census, (1, 2, 3)))
    joint = {str(b): lines(PLACE / f"census{b}.txt") for b in (49, 50, 51)}
    joint["52"] = lines(WORK / "census52.txt")
    source = read_json(ROOT / "results/coarse_frontier.json")
    report = count_all({"joint": joint}, source)[:3]
    proof = {
        "zero_rows_by_depth": {str(k): n for k, n in hist.items()},
        "combined_flags_sha256": sha(flags),
        "joint": joint,
        "independent_checked": physical_audit(),
        "reduction_coverage": report,
        "global_51": "open",
        "global_50": "open",
        "global_49": "open",
    }
    proof["remaining_partition_workload"] = workload(proof, rebuild=True)
    proof.update(whole_cube(proof))
    write_json(OUTPUT, proof)
    return proof


def workload(proof, rebuild=False):
    result = {}
    for row in proof["reduction_coverage"]:
        b = row["budget"]
        path = PLACE / f"obligations{b}.txt"
        if rebuild:
            with path.open("w") as out:
                subprocess.run(
                    [
                        binary("shorter_obligations"),
                        DIST,
                        PLACE / "flags.u8",
                        COARSE / "distance.u8",
                        str(b),
                    ],
                    check=True,
                    stdout=out,
                )
        result[str(b)] = lines(path)
    validate_workload(proof, result)
    return result


def validate_workload(proof, result):
    from collections import Counter

    for row in proof["reduction_coverage"]:
        b = row["budget"]
        expected = Counter()
        for r, _, n, _ in row["open_by_coarse_actual_depth"]:
            expected[r] += n
        rows = result[str(b)]
        p.require([r[0] for r in rows] == sorted(expected), "remaining coarse strata")
        for r, orbits, physical, jobs, layouts, vol, a, b0, c, sg, side in rows:
            p.require(
                layouts == expected[r]
                and 0 < orbits <= physical <= 48 * orbits
                and orbits <= jobs <= 35 * orbits
                and 0 < vol <= 35**3
                and 0 <= side < 3
                and sg in (0, 1)
                and (a | b0 | c) == p.FULL
                and all(x.bit_count() == 8 for x in (a, b0, c)),
                "independent orbit census",
            )


def maximum_blocks(work, workers):
    from entrance_shells import emit
    from partition_cover import GEO, TRANS, short_suffixes
    from research.replay import deposit
    from research.return_geometry import symmetries

    sym = symmetries()
    suffix = short_suffixes({8})[8]
    output = {}
    for b in (51, 50, 49):
        jobs = []
        cells = work[str(b)]
        folder = PLACE / f"max-{b}"
        folder.mkdir(parents=True, exist_ok=True)
        for cell in cells:
            r, _, _, _, _, _, a, b0, c, sg, side = cell
            axes = (a, b0, c)
            A = axes[side]
            B = p.norm(axes[(side + 1) % 3], p.FULL ^ A)
            jobs.extend(
                (35 * r + i, A, B, deposit(split, A), sg)
                for i, split in enumerate(p.SPLITS)
            )
        cases = folder / "cases.txt"
        emit(cases, jobs)
        exe = binary("path_cuts")
        cost = b - 36
        cap, target = {51: (6000, 1050000), 50: (24000, 1000000), 49: (60000, 850000)}[
            b
        ]
        subprocess.run(
            [
                exe,
                DIST,
                GEO,
                TRANS,
                suffix,
                cases,
                str(cost),
                "8",
                str(cap),
                "3",
                str(target),
                "0",
                str(workers),
                folder,
            ],
            check=True,
            env={**os.environ, "CUBE_PACK_PREFIXES": "1"},
        )
        results = sorted(lines(folder / "results.txt"))
        keep = [r for r in results if r[2] == 0]
        p.require(
            [r[0] for r in results] == sorted(j[0] for j in jobs), "maximum block rows"
        )
        passed = {r[0] for r in keep}
        goodjobs = folder / "passed.txt"
        emit(goodjobs, (j for j in jobs if j[0] in passed))
        blob = folder / "passed.bin"
        n, m = map(
            int,
            subprocess.check_output(
                [
                    binary("row_archive"),
                    goodjobs,
                    blob,
                    *sorted(folder.glob("prefixes-*.txt")),
                ],
                text=True,
            ).split(),
        )
        p.require(n == len(keep) and m >= n, "maximum block word archive")
        replay = folder / "reverse"
        subprocess.run(
            [
                exe,
                "-",
                GEO,
                TRANS,
                suffix,
                goodjobs,
                str(cost),
                "8",
                "1",
                "0",
                "1",
                "0",
                str(workers),
                replay,
                blob,
            ],
            env={**os.environ, "CUBE_REVERSE_MATCH_ORDER": "1"},
            check=True,
        )
        p.require(
            sorted(lines(replay / "results.txt")) == keep,
            "maximum block reverse replay",
        )
        rows = []
        for cell in cells:
            r, _, _, _, _, vol, a, b0, c, sg, side = cell
            weight = len({tuple(sorted(f(x) for x in (a, b0, c))) for f, _ in sym})
            good = sum(35 * r + i in passed for i in range(35))
            rows.append(
                {
                    "coarse_radius": r,
                    "axes": [a, b0, c],
                    "sign": sg,
                    "chosen_axis": side,
                    "orbit_weight": weight,
                    "open_splits_in_partition": vol,
                    "passed_of_35": good,
                    "fully_covered_layouts": weight * 35**3 if good == 35 else 0,
                }
            )
        output[str(b)] = {
            "partitions": rows,
            "physical_words_replayed": m,
            "accepted_results": keep,
        }
        print("maximum partitions", b, [r["passed_of_35"] for r in rows], flush=True)
    return output


def maxima_archive(ledger, publish=False, replay=False, workers=8):
    import gzip
    import shutil

    from entrance_shells import emit
    from partition_cover import GEO, TRANS, atomic_gzip, short_suffixes
    from research.replay import deposit

    cert = ROOT / "certificates/shorter_maxima_words.gz"
    wave = read_json(OUTPUT)["remaining_partition_workload"]
    archive_groups = []
    if publish:
        for b in (51, 50, 49):
            f = PLACE / f"max-{b}/passed.bin"
            ledger[str(b)]["prefix_group"] = {
                "bytes": f.stat().st_size,
                "sha256": sha(f),
            }
            archive_groups.append(f)

        def writer(z):
            for f in archive_groups:
                with f.open("rb") as src:
                    shutil.copyfileobj(src, z, 1 << 22)

        atomic_gzip(cert, writer)
        ledger["archive_sha256"] = sha(cert)
    p.require(
        sha(cert) == ledger["archive_sha256"], "maximum partition archive checksum"
    )
    suffix = short_suffixes({8})[8] if replay else None
    if replay:
        p.require(
            reference_text_sha(suffix) == read_json(REPORT)["suffix8_sha256"], "physical suffix table"
        )
    with gzip.open(cert, "rb") as z:
        for b in (51, 50, 49):
            proof = ledger[str(b)]
            cells = wave[str(b)]
            jobs = []
            good = {v[0]: v[1] for v in proof["accepted_results"]}
            p.require(
                len(good) == len(proof["accepted_results"])
                and all(v[2] == 0 for v in proof["accepted_results"]),
                "acceptable matching rows",
            )
            for cell, piece in zip(cells, proof["partitions"], strict=True):
                r, _, _, _, _, vol, a, b0, c, sg, side = cell
                axes = (a, b0, c)
                A = axes[side]
                B = p.norm(axes[(side + 1) % 3], p.FULL ^ A)
                n = sum(35 * r + i in good for i in range(35))
                p.require(
                    list(axes) == piece["axes"]
                    and r == piece["coarse_radius"]
                    and sg == piece["sign"]
                    and vol == piece["open_splits_in_partition"]
                    and n == piece["passed_of_35"],
                    "maximum physical block",
                )
                jobs.extend(
                    (35 * r + i, A, B, deposit(split, A), sg)
                    for i, split in enumerate(p.SPLITS)
                    if 35 * r + i in good
                )
            p.require(len(jobs) == len(good), "unexpected accepted row")
            if replay:
                where = PLACE / f"max-{b}"
                where.mkdir(parents=True, exist_ok=True)
                raw = where / "portable.bin"
                meta = proof["prefix_group"]
                remain = meta["bytes"]
                with raw.open("wb") as f:
                    while remain:
                        part = z.read(min(remain, 1 << 22))
                        p.require(bool(part), "truncated group")
                        f.write(part)
                        remain -= len(part)
                p.require(sha(raw) == meta["sha256"], "maximum group digest")
                cases = where / "portable.txt"
                emit(cases, jobs)
                out = where / "portable"
                cost = b - 36
                subprocess.run(
                    [
                        binary("path_cuts"),
                        "-",
                        GEO,
                        TRANS,
                        suffix,
                        cases,
                        str(cost),
                        "8",
                        "1",
                        "0",
                        "1",
                        "0",
                        str(workers),
                        out,
                        raw,
                    ],
                    check=True,
                    env={**os.environ, "CUBE_REVERSE_MATCH_ORDER": "1"},
                )
                p.require(
                    sorted(lines(out / "results.txt")) == proof["accepted_results"],
                    "maximum word replay",
                )
        if replay:
            p.require(not z.read(1), "trailing words")
    return ledger


def maximum_incidences(proof, ledger):
    """Count newly certified split triples of each (coarse, actual) depth."""
    from collections import Counter
    from itertools import product

    from entrance_shells import emit
    from research.replay import deposit
    from research.return_geometry import symmetries

    result = {}
    sym = symmetries()
    for b in (49, 50, 51):
        data = ledger[str(b)]
        good = {r[0] for r in data["accepted_results"]}
        cases = []
        for cell in data["partitions"]:
            r = cell["coarse_radius"]
            axes = cell["axes"]
            for side, A in enumerate(axes):
                B = p.norm(axes[(side + 1) % 3], p.FULL ^ A)
                cases.extend(
                    (105 * r + 35 * side + j, A, B, deposit(split, A), cell["sign"])
                    for j, split in enumerate(p.SPLITS)
                )
        where = PLACE / f"max-{b}"
        where.mkdir(parents=True, exist_ok=True)
        rows = where / "all-105.txt"
        emit(rows, cases)
        path = where / "all-flags.txt"
        subprocess.run(
            [binary("orbit_flags"), DIST, PLACE / "flags.u8", rows, path, str(52 - b)],
            check=True,
        )
        flags = {i: (d, flag) for i, d, flag in lines(path)}
        p.require(len(flags) == len(cases), "real split orbit positions")
        cells = next(
            r["open_by_coarse_actual_depth"]
            for r in proof["reduction_coverage"]
            if r["budget"] == b
        )
        caps = {(r, d): cap for r, d, _, cap in cells}
        amounts = Counter()
        for cell in data["partitions"]:
            r = cell["coarse_radius"]
            axes = cell["axes"]
            side = cell["chosen_axis"]
            weight = len({tuple(sorted(f(x) for x in axes)) for f, _ in sym})
            p.require(weight == cell["orbit_weight"], "maximal orbit weight")
            lists = [
                [
                    flags[105 * r + 35 * k + i][0]
                    for i in range(35)
                    if flags[105 * r + 35 * k + i][1] == 0
                ]
                for k in range(3)
            ]
            n = sum((r, min(v)) in caps for v in product(*lists))
            p.require(
                n == cell["open_splits_in_partition"], "maximum open triple count"
            )
            lists[side] = [
                flags[105 * r + 35 * side + i][0]
                for i in range(35)
                if flags[105 * r + 35 * side + i][1] == 0 and 35 * r + i in good
            ]
            for dd in product(*lists):
                d = min(dd)
                if (
                    (r, d) in caps and d < 12
                ):  # reserve the three-far cell for its own certificate
                    amounts[r, d] += weight
        result[str(b)] = [
            [r, d, n, caps[r, d]] for (r, d), n in sorted(amounts.items())
        ]
    return result


def three_far_gain(proof):
    import gzip
    import json

    from joint_far import CERT as FAR_CERT
    from joint_far import REPORT as FAR_REPORT
    from joint_far import report as far_totals
    from matching_global import MATCHINGS
    from prefix_ball import CENTRES

    with gzip.open(FAR_CERT, "rt", encoding="ascii") as stream:
        cert = json.load(stream)
    far = read_json(FAR_REPORT)
    p.require(
        cert["report"] == far and all(far[k] == v for k, v in far_totals(cert).items()),
        "three-far branch ledgers disagree",
    )
    by_budget = {r["budget"]: r for r in proof["reduction_coverage"]}
    gain = {}
    for b in (49, 50):
        cells = [
            (n, cap)
            for _, d, n, cap in by_budget[b]["open_by_coarse_actual_depth"]
            if d == 12
        ]
        layouts = sum(n for n, _ in cells)
        if b == 50:
            p.require(
                layouts <= far["full_centre_and_wing_sign_layouts"]
                and far["entry_bound"] == 14,
                "far branch at budget fifty",
            )
            saved = sum(n * cap for n, cap in cells)
        else:
            p.require(
                layouts == far["full_centre_and_wing_sign_layouts"],
                "a far layout was already removed",
            )
            # Every one of the 49-step certified far layouts is in an open
            # cell. Use its smallest possible marginal gain across these cells.
            saved = far["layouts_covered_at_49"] * min(cap for _, cap in cells)
        gain[str(b)] = saved
    return {
        "source_sha256": sha(FAR_REPORT),
        "layout_matching_pairs_added_to_wave": gain,
        "layout_matching_population": CENTRES * MATCHINGS,
    }


def whole_cube(proof):
    older = read_json(REPORT)["shorter_bounds"]["budgets"]
    base = {52: Fraction(1)}
    candidates = {}
    far = three_far_gain(proof)
    maxima_path = ROOT / "results/shorter_maxima.json"
    maxima = read_json(maxima_path)
    gain_max = {}
    for row in proof["reduction_coverage"]:
        b = str(row["budget"])
        caps = {(r, d): (n, cap) for r, d, n, cap in row["open_by_coarse_actual_depth"]}
        triples = maxima["incremental_cells"][b]
        p.require(
            len(triples) == len({(r, d) for r, d, _, _ in triples})
            and all(
                d < 12 and 0 < n <= caps[r, d][0] and cap == caps[r, d][1]
                for r, d, n, cap in triples
            ),
            "overlapping maximal-partition gains",
        )
        gain_max[b] = sum(n * cap for _, _, n, cap in triples)
    for row in proof["reduction_coverage"]:
        b = row["budget"]
        previous = Fraction(*older[str(b)]["reduction_only_fraction"])
        rescued = Fraction(
            far["layout_matching_pairs_added_to_wave"].get(str(b), 0)
            + gain_max[str(b)],
            far["layout_matching_population"],
        )
        base[b] = max(previous, Fraction(*row["fraction"]) + rescued)
        cells = row["open_by_coarse_actual_depth"]
        candidates[str(b)] = {
            "layouts_at_most": sum(n for _, _, n, _ in cells),
            "layout_matching_pairs_at_most": sum(n * cap for _, _, n, cap in cells),
        }
    return {
        "baseline_report_sha256": sha(REPORT),
        "whole_cube": combine_outer_tails(base),
        "three_far_gain": far,
        "maximum_partition_report_sha256": sha(maxima_path),
        "maximum_partition_new_layout_matching_pairs": gain_max,
        "wave_remainders": candidates,
    }


def check():
    proof = read_json(OUTPUT)
    src = read_json(ROOT / "results/coarse_frontier.json")
    p.require(
        count_all({"joint": proof["joint"]}, src)[:3] == proof["reduction_coverage"],
        "lower full-population census",
    )
    p.require(
        all(proof[k] == v for k, v in whole_cube(proof).items()),
        "mixed outer-tail bounds",
    )
    validate_workload(proof, proof["remaining_partition_workload"])
    samples = proof["independent_checked"]
    p.require(
        set(samples) == {"1", "2"}
        and all(0 < s["new_positive"] <= s["checked"] for s in samples.values()),
        "physical audit counts",
    )
    return proof


if __name__ == "__main__":
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument("--rebuild", action="store_true")
    a.add_argument(
        "--audit",
        action="store_true",
        help="repeat the physical neighbour checks on the saved dense flags",
    )
    a.add_argument(
        "--maxima",
        action="store_true",
        help="regenerate and replay all 35 splits on each maximum-volume partition",
    )
    a.add_argument("--workers", type=int, default=8)
    a.add_argument(
        "--replay-maxima",
        action="store_true",
        help="replay maximum-block prefixes from the portable archive",
    )
    opts = a.parse_args()
    r = compute() if opts.rebuild else check()
    if opts.maxima or opts.replay_maxima:
        stored = read_json(ROOT / "results/shorter_maxima.json")
        maxima_archive(stored, replay=opts.replay_maxima, workers=opts.workers)
        if opts.maxima or opts.replay_maxima:
            p.require(
                maximum_incidences(r, stored) == stored["incremental_cells"],
                "physical selected-row increments",
            )
        if opts.maxima:
            observed = maximum_blocks(r["remaining_partition_workload"], opts.workers)
            p.require(
                all(
                    all(stored[b][k] == v for k, v in row.items())
                    for b, row in observed.items()
                ),
                "maximum block outcomes",
            )
    if opts.audit:
        p.require(
            sha(PLACE / "flags.u8") == r["combined_flags_sha256"],
            "changed propagation flags",
        )
        p.require(
            physical_audit() == r["independent_checked"], "physical neighbour replay"
        )
    print([(b, row["percent_lower_truncated_6"]) for b, row in r["whole_cube"].items()])
