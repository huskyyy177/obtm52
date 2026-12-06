"""Drop the six individual centre colours, but never average the shared wings.
Endpoint cases use the 8+8+8 partition, its actual sign, all three choices of
axis and all 35 real internal splits in a common physical frame.
"""

from pathlib import Path
import subprocess
from collections import defaultdict
from entrance_shells import emit, lines
from research import phase2 as p
from research.replay import deposit
from research.return_geometry import symmetries, geometry
from run import ROOT, BUILD, binary

D = BUILD / "coarse"
GEO = D / "geometry.txt"


def aligned_inputs():
    D.mkdir(parents=True, exist_ok=True)
    geometry(GEO)
    axes = (255, 65280, 16711680)
    syms = symmetries()
    jobs = []
    ids = {}
    rows = []
    for i, a in enumerate(axes):
        b = p.norm(axes[(i + 1) % 3], p.FULL ^ a)
        for k, m in enumerate(p.SPLITS):
            c = deposit(m, a)
            x = (a, b, c, 0)
            if x not in ids:
                j = len(jobs)
                jobs.append(x)
                for sc, sw in syms:
                    ca = sc(a)
                    key = ca, p.norm(sc(b), p.FULL ^ ca), p.norm(sc(c), ca), 0
                    ids.setdefault(
                        key, (j, tuple(sw(1 << l).bit_length() - 1 for l in range(24)))
                    )
            j, w = ids[x]
            rows.append((i, k, j, *w))
    p.require(len(rows) == 105 and len(ids) == 105, "aligned projection orbits")
    emit(D / "aligned.txt", ((0, *x) for x in jobs))
    emit(D / "axes.txt", rows)
    return jobs, rows


def far_jobs():
    return [(3, 463367, 1598688, 1), (4, 198426, 6838432, 0)]


def orbit_triples():
    from itertools import product

    axes = (255, 65280, 16711680)
    halves = [deposit(k, a) for a in axes for k in p.SPLITS]
    group = [
        [
            halves.index(p.norm(action(v), action(axes[i // 35])))
            for i, v in enumerate(halves)
        ]
        for action, _ in symmetries()
    ]
    todo = set(product(range(35), range(35, 70), range(70, 105)))
    rows = []
    while todo:
        t = min(todo)
        orbit = {tuple(sorted(g[i] for i in t)) for g in group}
        todo.difference_update(orbit)
        rows.append([len(rows), *t, len(orbit)])
    p.require(
        len(rows) == 1182 and sum(r[-1] for r in rows) == 35**3, "aligned colour orbits"
    )
    return rows


def matching_rank(pairs):
    mate = {x: y for a, b in pairs for x, y in ((a, b), (b, a))}
    avail = p.FULL
    rank = 0
    p.require(len(mate) == 24, "incomplete matching")
    for i in range(12):
        x = (avail & -avail).bit_length() - 1
        avail ^= 1 << x
        y = mate[x]
        p.require(avail >> y & 1, "invalid mate")
        rank = rank * (23 - 2 * i) + (avail & ((1 << y) - 1)).bit_count()
        avail ^= 1 << y
    return rank


def seven(rows, rank_lists):
    from research.entrance_inventory import unrank

    bad = [set() for _ in range(3)]
    for a, k, j, *w in rows:
        for r in rank_lists[j]:
            bad[a].add(matching_rank([(w[u], w[v]) for u, v in unrank(r)]))
    return {
        "single": [len(s) for s in bad],
        "pair": [len(bad[i] & bad[(i + 1) % 3]) for i in range(3)],
        "triple": len(set.intersection(*bad)),
    }


def negative_one():
    from research.entrance_inventory import unrank
    from research.return_geometry import move, targets_with_cuts

    A = (255, 3394560, 13382400)
    C = (53, 1132544, 4461056)
    rank = 316234133937
    hs = set(p.legal_cuts(unrank(rank), 1))
    p.require(len(hs) == 1024, "signed cuts")
    temp = D / "one-audit"
    temp.mkdir(exist_ok=True, parents=True)
    geometry(GEO)
    emit(
        temp / "jobs.txt",
        ((0, a, p.norm(A[(i + 1) % 3], p.FULL ^ a), C[i], 1) for i, a in enumerate(A)),
    )
    with (temp / "log").open("w") as f:
        subprocess.run(
            [binary("return_meet"), GEO, "7", temp / "jobs.txt", "0", temp / "cuts"],
            stdout=f,
            check=True,
        )
    hit = set(h for i, h, b in lines(temp / "cuts"))
    p.require(hit.isdisjoint(hs) and len(hit) == 25398, "seven-turn obstruction")
    return rank


def prefix_replay(workers):
    from concurrent.futures import ThreadPoolExecutor
    import gzip, hashlib, itertools

    exe = binary("replay_coarse")
    probe = binary("signed_eliminate")
    where = D / "replay14"
    where.mkdir(parents=True, exist_ok=True)
    jobs, _ = aligned_inputs()
    rows = []
    for j, a, b, sg in far_jobs():
        rows.extend(
            [35 * j + k, a, b, deposit(x, a), sg] for k, x in enumerate(p.SPLITS)
        )
    emit(where / "cases.txt", rows)
    aligned = [(255, 65280, 16711680), (65280, 255, 16711680), (16711680, 255, 65280)]
    raw = []
    for a, b, _ in aligned:
        raw.extend((0, a, b, deposit(k, a), 0) for k in p.SPLITS)
    emit(where / "splits.txt", raw)
    with (where / "generation.log").open("w") as out:
        subprocess.run(
            [
                binary("return_meet"),
                GEO,
                "3",
                where / "splits.txt",
                "0",
                where / "raw-cuts.txt",
            ],
            stdout=out,
            check=True,
        )
    suffix = [[*raw[i][1:], h, d] for i, h, d in lines(where / "raw-cuts.txt")]
    emit(where / "suffix.txt", suffix)
    cert = ROOT / "certificates/coarse_far14.words.gz"
    dec = gzip.decompress(cert.read_bytes())
    p.require(
        hashlib.sha256(dec).hexdigest()
        == "9e5b255f2657ba8ecea4b76aa11af285ee5e0fa4acc1cf6b7a573ff866070d8b",
        "prefix digest",
    )
    records = (line.split(b" ", 1) for line in dec.splitlines())
    counts = []
    for k, lines0 in itertools.groupby(records, key=lambda x: int(x[0])):
        words = [v + b"\n" for _, v in lines0]
        (where / f"{k}.words").write_bytes(b"".join(words))
        counts.append((k, len(words)))
    p.require(
        [i for i, n in counts] == [r[0] for r in rows]
        and sum(n for i, n in counts) == 497495,
        "word enumeration",
    )
    rs = subprocess.check_output(
        [exe, GEO, where / "suffix.txt", where / "cases.txt", where, "14", where, "-1"],
        text=True,
    )
    summary = [list(map(int, v.split())) for v in rs.splitlines()]
    p.require(
        [r[:2] for r in summary] == [list(x) for x in counts], "prefix replay row gap"
    )

    def check(row):
        i, _, _, _, sign = row
        out = subprocess.check_output(
            [
                probe,
                where / f"{i}.u8",
                "0",
                str(sign),
                str(max(1, workers // 3)),
                where / f"{i}.example",
                "one",
            ],
            text=True,
        )
        return int(out.splitlines()[0].split()[-1])

    with ThreadPoolExecutor(min(workers, 3)) as pool:
        result = list(pool.map(check, rows))
    p.require(result == [0] * 70, "missed matching on far partition")
    return summary


def count_all(data, report):
    from matching_global import MATCHINGS
    from prefix_ball import CENTRES, G4
    from fractions import Fraction
    from run import read_json

    total_ceil = report["six_turn_max_misses"]
    old = read_json(ROOT / "results/terminal_layers.json")
    whole = []
    for prev in old["whole_cube"]:
        B = prev["budget"]
        joint = data["joint"][str(B)]
        hit = 0
        uncertain = []
        p.require([r[0] for r in joint] == list(range(13)), "coarse layers")
        p.require(sum(r[1] for r in joint) * 35**3 == CENTRES, "partition weights")
        for k, (d, n, prior, _) in enumerate(prev["classes_by_minimum_depth"]):
            p.require(sum(r[2 + k] for r in joint) == n, "old raw centre distribution")
            for r in joint:
                coarse = r[0]
                size = r[2 + k]
                un = r[9 + k] if k else 0
                p.require(0 <= un <= size, "invalid subset")
                if r[0] + 43 <= B or prior == MATCHINGS:
                    good = MATCHINGS
                elif r[0] + 42 == B:
                    good = max(prior, MATCHINGS - total_ceil)
                else:
                    good = prior
                hit += (size - un) * MATCHINGS + un * good
                if un and good < MATCHINGS:
                    uncertain.append([coarse, d, un, MATCHINGS - good])
        f = Fraction(hit, CENTRES * MATCHINGS)
        states = f * G4
        p.require(states.denominator == 1, "nonintegral cube count")
        pc = hit * 100000000 // (CENTRES * MATCHINGS)
        whole.append(
            {
                "budget": B,
                "fraction": [f.numerator, f.denominator],
                "visible_states_at_least": int(states),
                "percent_lower_truncated_6": f"{pc // 1000000}.{pc % 1000000:06d}",
                "open_by_coarse_actual_depth": [r for r in uncertain],
            }
        )
    return whole


def load_certificate():
    import gzip, json

    return json.loads(
        gzip.decompress((ROOT / "certificates/coarse_frontier.json.gz").read_bytes())
    )


def verify(data):
    from run import read_json
    from research.entrance_inventory import unrank
    from research.return_geometry import move, targets_with_cuts

    jobs, axis = aligned_inputs()
    p.require(data["aligned_reps"] == [list(j) for j in jobs], "representative order")
    ranks = data["seven_missed"]
    p.require(all(s == sorted(set(s)) for s in ranks), "duplicate signed rank")
    seven_counts = seven(axis, ranks)
    p.require(
        seven_counts == {"single": [5208] * 3, "pair": [26] * 3, "triple": 0},
        "shared matching survives",
    )
    orbits = orbit_triples()
    special = [r for r in orbits if all(axis[i][2] == 5 for i in r[1:4])]
    p.require(
        len(special) == 12 and sum(x[-1] for x in special) == 512,
        "special triple orbit",
    )
    tested = data["six_special_counts"]
    p.require([r[:5] for r in tested] == special, "six-turn orbit mismatch")
    single = data["six_single_upper"]
    p.require(
        single[5] is None
        and all(
            isinstance(v, int) and 0 <= v <= 104428968
            for i, v in enumerate(single)
            if i != 5
        ),
        "single-axis bound",
    )
    mx = max([v for v in single if v is not None] + [r[6] for r in tested])
    witness = data["seven_word"]
    p.require(
        witness["rank"] == 315542677992
        and witness["cut"] in set(p.legal_cuts(unrank(witness["rank"]), 0)),
        "witness physical sign",
    )
    x = jobs[5]
    h = witness["cut"]
    for m in witness["word"]:
        x = move(x, m)
        h = p.norm(p.EW[m](h))
    p.require(
        len(witness["word"]) == 7 and (*x, h) in targets_with_cuts(), "physical word"
    )
    seed = data["shell3"]
    p.require(
        [r[0] for r in seed] == list(range(406))
        and all(row[2] in (0, 1) for row in seed),
        "third-sphere seed rows",
    )
    rr = data["far_replay"]
    p.require(
        [r[0] for r in rr] == list(range(105, 175))
        and min(r[2] for r in rr) > 0
        and sum(r[1] for r in rr) == 497495,
        "far prefix rows",
    )
    spheres = [r[1] for r in data["joint"]["52"]]
    p.require(
        spheres
        == [
            1,
            3,
            54,
            717,
            9042,
            118602,
            1539456,
            19410281,
            219883010,
            1487903292,
            1414560544,
            11745588,
            0,
        ],
        "coarse distance layers",
    )
    report = {
        "metric": "OBTM",
        "global_52": "open",
        "global_51": "open",
        "global_50": "open",
        "coarse_diameter": 11,
        "partition_parity_keys": sum(spheres),
        "coarse_layers": spheres,
        "aligned_radius_7": seven_counts,
        "aligned_uniform_entry_radius": 7,
        "six_turn_max_misses": mx,
        "six_turn_worst_labelled_endpoint_orbit": max(tested, key=lambda r: r[6])[:5],
        "depth_one_entry_7_obstruction": 316234133937,
        "uniform_shell3_cost_8": sum(1 for r in seed if not r[2]),
        "far_partitions_at_entry_14": far_jobs(),
        "far_replayed_words": sum(r[1] for r in rr),
        "far_replay_minimum_return_cuts": min(r[2] for r in rr),
    }
    if data.get("fourth") is not None:
        a = data["fourth"]["inherited"]
        z = data["fourth"]["direct"]
        p.require(
            sorted(a + [r[0] for r in z]) == list(range(4421))
            and all(r[2] in (0, 1) for r in z),
            "fourth-sphere partition",
        )
        report["uniform_shell4_cost_9"] = len(a) + sum(r[2] == 0 for r in z)
    report["uniform_d11_at_entry_16"] = data["weighted"]["counts_in_order_16_15_14_13"][
        11
    ][1]
    if data.get("rescue") is not None:
        from coarse_rescue import audit as rescue_audit
        actual = rescue_audit()
        p.require(actual == data["rescue"], "mixed stage seeds disagree")
        report["mixed_third_seeds_at_reduction24"] = len(actual["third_sphere_cases"])
        report["uniform_d11_at_reduction32"] = report.pop("uniform_d11_at_entry_16")
    report["whole_cube"] = count_all(data, report)
    if data.get("residual_workload"):
        w=data["residual_workload"]
        open_rows=next(r for r in report["whole_cube"] if r["budget"]==52)["open_by_coarse_actual_depth"]
        expected=[n for r,d,n,miss in open_rows]
        p.require(len(w)==6 and w[4:]==expected and w[3]==sum(expected) and 0<w[0]<=w[2]<=35*w[0] and w[0]<=w[1]<=48*w[0],"residual workload census")
        report["residual_workload"]={"partition_orbits":w[0],"physical_partitions":w[1],"sufficient_fixed_axis_rows":w[2],"remaining_layouts":w[3]}
    return report


def check_geometry():
    from audit import CP, EP, SIG
    from research.return_geometry import targets_with_cuts

    data = lines(GEO)
    p.require(
        data[:36] == [[*c, *w, q] for c, w, q in zip(CP, EP, SIG)],
        "move tables disagree with literal sticker actions",
    )
    p.require(
        data[36] == list(p.TARGET_C)
        and data[37:] == [list(k) for k in targets_with_cuts()],
        "joint root geometry",
    )


def direct_six_obstruction():
    from research.entrance_inventory import unrank

    tmp = D / "aligned-audit"
    tmp.mkdir(exist_ok=True, parents=True)
    geometry(GEO)
    check_geometry()
    axes = (255, 65280, 16711680)
    halves = (53, 13568, 3473408)
    rank = 315542677992
    emit(
        tmp / "rows",
        (
            (0, a, p.norm(axes[(i + 1) % 3], p.FULL ^ a), halves[i], 0)
            for i, a in enumerate(axes)
        ),
    )
    with (tmp / "search.log").open("w") as f:
        subprocess.run(
            [binary("return_meet"), GEO, "6", tmp / "rows", "0", tmp / "cuts"],
            check=True,
            stdout=f,
        )
    cuts = {h for _, h, _ in lines(tmp / "cuts")}
    p.require(
        len(cuts) == 13288 and cuts.isdisjoint(p.legal_cuts(unrank(rank), 0)),
        "lower bound on aligned entry",
    )
    return len(cuts)


def ensure_seeds(workers):
    from research.return_geometry import sphere_reps

    actual = sphere_reps(3)[3]
    base = BUILD / "entrance-proof"
    sf = base / "moment-three-sphere.txt"
    cuts = base / "moment-three-cuts.txt"
    p.require(
        sf.exists() and cuts.exists(),
        "regenerate depth-three moment cuts with entrance_shells.py --rebuild first",
    )
    rows = lines(sf)
    emit(
        D / "map-sphere3.txt", ((actual.index(tuple(row[1:])), row[-1]) for row in rows)
    )
    subprocess.run(
        [
            binary("sphere_eliminate"),
            cuts,
            D / "map-sphere3.txt",
            "8",
            str(workers),
            D / "seeds3",
            str(min(4, workers)),
        ],
        check=True,
    )


def fourth_rows():
    from collections import defaultdict
    from research.return_geometry import sphere_reps

    seeds = {r[0]: r for f in (D / "seeds3").glob("*.txt") for r in lines(f)}
    p.require(len(seeds) == 406, "missing third sphere")
    edges = defaultdict(list)
    for depth, j, cost, i, *transport in lines(BUILD / "entrance-proof/routes-4.txt"):
        p.require(depth == 4 and cost == 1, "one-turn transport")
        edges[j].append(i)
    layer = sphere_reps(4)[4]
    p.require(set(edges) == set(range(len(layer))), "fourth-sphere parents incomplete")
    inherited = {
        j for j, parents in edges.items() if any(seeds[i][2] == 0 for i in parents)
    }
    todo = sorted(
        set(edges) - inherited, key=lambda j: (-sum(seeds[i][1] for i in edges[j]), j)
    )
    return inherited, [[j, *layer[j]] for j in todo]


def rebuild_fourth(workers):
    inherited, todo = fourth_rows()
    emit(D / "sphere4-jobs.txt", todo)
    subprocess.run(
        [
            binary("sphere_metric"),
            GEO,
            D / "sphere4-jobs.txt",
            "9",
            str(workers),
            D / "seeds4",
        ],
        check=True,
    )
    records = sorted(r for f in (D / "seeds4").glob("*.txt") for r in lines(f))
    p.require(
        {r[0] for r in records} == {j[0] for j in todo}, "incomplete fourth sphere"
    )
    return [r[0] for r in records if r[2] == 0]


def rebuild_local(workers):
    """Generate independent short balls, signed matching trees and census inputs."""
    import numpy as np
    from array import array
    from hashlib import file_digest
    from research.fetch_phase1 import TOTAL

    jobs, rows = aligned_inputs()
    geom = binary("return_meet")
    exe = binary("signed_eliminate")
    ax = (255, 65280, 16711680)
    subprocess.run(
        [geom, GEO, "8", D / "aligned.txt", "0", D / "aligned-cuts.txt"], check=True
    )
    subprocess.run(
        [
            binary("coarse_cuts"),
            D / "aligned-cuts.txt",
            D / "axes.txt",
            D / "neutral.u8",
            D,
            D / "cells.u8",
        ],
        check=True,
    )
    for j in range(len(jobs)):
        for b in (6, 7):
            if b == 6 and j == 5:
                continue
            # Count mode avoids allocating multi-gigabyte lists for six-turn holes.
            at = f"{j}-{b}"
            args = [exe, D / f"{j}.u8", str(b), "0", str(workers), D / (at + ".u64")]
            mode = ["count"] if b == 6 else []
            v = subprocess.check_output(args + mode, text=True)
            (D / (at + ".log")).write_text(v)
    data = np.memmap(D / "cells.u8", "u1", mode="r", shape=(105, 1 << 23))
    special = [v for v in orbit_triples() if all(rows[i][2] == 5 for i in v[1:4])]
    for id, a, b, c, n in special:
        name = f"triple-{id}"
        path = D / "union.u8"
        np.minimum(np.minimum(data[a], data[b]), data[c]).tofile(path)
        out = subprocess.check_output(
            [exe, path, "6", "0", str(workers), D / (name + ".example"), "count"],
            text=True,
        )
        (D / (name + ".log")).write_text(out)
    ensure_seeds(workers)
    negative_one()
    direct_six_obstruction()
    with (BUILD / "phase1-all-distances.nibble").open("rb") as f:
        p.require(
            file_digest(f, "sha256").hexdigest() == TOTAL,
            "coarse source distance digest",
        )
    from coarse_wave import run

    subprocess.run([binary("coarse_census"),BUILD/"phase1-all-distances.nibble",D/"distance.u8"],check=True)
    run()
    four = rebuild_fourth(workers)
    run(four)
    from coarse_rescue import audit as audit_rescue, rebuild as rebuild_rescue
    resc = rebuild_rescue(workers);p.require(resc==audit_rescue(),"mixed seed reconstruction")
    run(four,resc["third_sphere_cases"])
    work=D/"wave-rescue"
    with (work/"workload.log").open("w") as f:
        subprocess.run([binary("remaining_rows"),BUILD/"phase1-all-distances.nibble",work/"combined.u8",D/"distance.u8",work/"rows.txt",work/"parts.txt"],stdout=f,check=True)



def from_workspace(replay, wave="wave-rescue"):
    import gzip, json
    from array import array
    from run import read_json

    jobs, axis = aligned_inputs()
    sets = []
    for j in range(10):
        vals = array("Q")
        vals.frombytes((D / f"{j}-7.u64").read_bytes())
        sets.append(sorted(vals))

    def counts(name):
        a, b, c, d = (D / (name + ".log")).read_text().splitlines()[0].split()
        p.require(a == "cuts" and c == "missing", "enumeration row")
        return [int(b), int(d)]

    special = [v for v in orbit_triples() if all(axis[i][2] == 5 for i in v[1:4])]
    tested = [[*v, *counts(f"triple-{v[0]}")] for v in special]
    use_four = wave in ("wave4", "wave-rescue")
    use_rescue = wave == "wave-rescue"
    if use_rescue:
        from coarse_rescue import audit as rescue_audit
        rescue = rescue_audit()
    else:
        rescue = None
    fourth = None
    if use_four:
        inherited, todo = fourth_rows()
        w4 = sorted(r for f in (D / "seeds4").glob("*.txt") for r in lines(f))
        p.require(
            [r[0] for r in w4] == sorted(row[0] for row in todo),
            "fourth sphere incomplete",
        )
        fourth = {"inherited": sorted(inherited), "direct": w4}
    return {
        "version": 3 if use_rescue else (2 if use_four else 1),
        "rescue": rescue,
        "fourth": fourth,
        "aligned_reps": jobs,
        "residual_workload":lines(D/wave/"workload.log")[0] if (D/wave/"workload.log").is_file() else None,
        "seven_missed": sets,
        "six_single_upper": [
            counts(f"{i}-6")[1] if i != 5 else None for i in range(10)
        ],
        "six_special_counts": tested,
        "seven_word": {
            "rank": 315542677992,
            "cut": 2371437,
            "word": [25, 2, 3, 10, 15, 22, 0],
        },
        "shell3": sorted(row for f in (D / "seeds3").glob("*.txt") for row in lines(f)),
        "far_replay": replay,
        "joint": {str(b): lines(D / wave / f"census{b}.txt") for b in range(49, 53)},
        "weighted": read_json(D / wave / "weighted.json"),
    }


if __name__ == "__main__":
    import argparse, json, gzip
    from run import write_json, read_json

    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--rebuild", action="store_true")
    ap.add_argument("--replay", action="store_true")
    ap.add_argument("--publish", action="store_true")
    ap.add_argument("--workers", type=int, default=15)
    o = ap.parse_args()
    out = ROOT / "results/coarse_frontier.json"
    if o.rebuild:
        rebuild_local(o.workers)
    if o.replay or o.publish or o.rebuild:
        d = prefix_replay(o.workers)
        negative_one()
        direct_six_obstruction()
        if o.publish or o.rebuild:
            data = from_workspace(d)
            report = verify(json.loads(json.dumps(data)))
            f = ROOT / "certificates/coarse_frontier.json.gz"
            raw = (json.dumps(data, separators=(",", ":")) + "\n").encode("ascii")
            if o.publish:
                f.write_bytes(gzip.compress(raw, mtime=0))
                write_json(out, report)
            else:
                p.require(
                    data["joint"] == load_certificate()["joint"]
                    and json.loads(json.dumps(report)) == read_json(out),
                    "independent reconstruction",
                )
        else:
            p.require(
                d == load_certificate()["far_replay"], "physical prefix replay changed"
            )
    else:
        report = verify(load_certificate())
        p.require(
            json.loads(json.dumps(report)) == read_json(out), "coarse report mismatch"
        )
        print(
            [
                (r["budget"], r["percent_lower_truncated_6"])
                for r in report["whole_cube"]
            ]
        )
