"""Exhaust the remaining OBTM rows. Every accepted row covers every wing matching.

--replay reads explicit physical prefixes from the portable archive. --census
re-enumerates all three splits using the checked upstream centre distance table.
--publish requires the exact set of terminal obligations, irrespective of row order.
"""

import argparse
import gzip
import json
import os
import struct
import subprocess
from fractions import Fraction

from entrance_shells import emit, lines
from matching_global import MATCHINGS
from prefix_ball import CENTRES, G4
from research import phase2 as p
from residual_paths import CERT as PRIOR_CERT
from residual_paths import DAG, GEO, WORK, D, direct_budgets, reference_text_sha, sha
from run import BUILD, ROOT, binary, read_json, write_json
from terminal_layers import TRANS

HERE = D / "cover52"
ARCHIVE = ROOT / "certificates/partition_cover_words.gz"
CERT = ROOT / "certificates/partition_cover_rows.gz"
REPORT = ROOT / "results/partition_cover.json"
DIST = BUILD / "phase1-all-distances.nibble"
FAR = BUILD / "terminal-cover/all12.txt"
# Stage entry budget, suffix budget, input file, generation parameters.
FAMILIES = {
    "short16": (16, 7, "required.txt", 2600, 470000),
    "long16": (16, 8, "required.txt", 6000, 1290000),
    "retry16": (16, 8, "required.txt", 24000, 1340000),
    "far15": (15, 8, "far", 12000, 1175000),
    "retryfar15": (15, 8, "far", 32000, 1330000),
    "trial15": (15, 8, "required.txt", 700, 370000),
    "trial14": (14, 8, "required.txt", 24000, 1000000),
}
FOLDERS = {"short16": "full16", "long16": "fast16", "trial14": "broad14"}


def prior():
    return json.loads(gzip.decompress(PRIOR_CERT.read_bytes()))


def unpack(z):
    a = z >> 25
    bc = (z >> 1) & p.FULL
    return a, bc & ~a, bc & a, z & 1


def census():
    import numpy as np

    from research.return_geometry import symmetries
    from residual_paths import check_portable

    cert = prior()
    check_portable(cert)
    symmetries()  # All 48 preserve signed targets and conjugate legal moves.
    allaxes = D / "all-axis"
    sizes = DAG / "replay-certificate/11.sizes"
    p.require(
        sha(sizes) == cert["final_sizes_sha256"]
        and sha(allaxes / "all-axis.sizes") == cert["axis_sizes_sha256"]
        and reference_text_sha(WORK / "parts.txt") == cert["parts_sha256"]
        and sha(DIST) == cert["distance_table_sha256"],
        "prior inputs",
    )
    roots = np.fromfile(DAG / "roots.u32", "<u4")
    designated = np.fromfile(sizes, "<i4")[roots]
    for i, cost in direct_budgets(cert["families"]).items():
        if cost <= 16:
            designated[i] = 0
    nodes = np.memmap(DAG / "11.nodes", "<u8", mode="r").reshape(-1, 2)
    HERE.mkdir(parents=True, exist_ok=True)
    zero = HERE / "designated-zero.txt"
    np.savetxt(zero, np.unique(nodes[roots[designated == 0], 1]), fmt="%d")
    # Reproduce row choices without using the order that the search happened to take.
    parts = np.loadtxt(WORK / "parts.txt", dtype="i8")
    ns = parts[:, 7:10]
    starts = np.r_[0, np.cumsum(ns.ravel())[:-1]].reshape(-1, 3)
    ids = np.fromfile(allaxes / "root-rows.u32", "<u4")
    bounds = np.fromfile(allaxes / "all-axis.sizes", "<i8")[ids]
    slots = np.repeat(
        starts[np.arange(len(parts)), parts[:, 10]] - parts[:, 11], parts[:, 12]
    ) + np.arange(len(roots))
    bounds[slots[designated == 0]] = 0
    open_row = bounds != 0
    counts = np.add.reduceat(open_row.astype("i8"), starts.ravel()).reshape(-1, 3)
    chosen = counts.argmin(axis=1)
    need = counts[np.arange(len(parts)), chosen]
    volume = counts.prod(axis=1) * parts[:, 6]
    order = np.lexsort(
        (np.arange(len(parts)), -(volume // np.maximum(1, need)), parts[:, 5])
    )
    required = {}
    raw = np.memmap(allaxes / "all-centres.u64", "<u8", mode="r")
    for i in order[need[order] > 0]:
        side = chosen[i]
        start = starts[i, side]
        end = start + ns[i, side]
        for key in ids[start:end][open_row[start:end]]:
            required[int(key)] = unpack(int(raw[key]))
    emit(HERE / "required.txt", ((i, *x) for i, x in required.items()))
    subprocess.run(
        [
            binary("partition_cover"),
            DIST,
            WORK / "combined.u8",
            WORK / "parts.txt",
            allaxes,
            zero,
            HERE / "physical-rows.txt",
            HERE / "physical-summary.txt",
            HERE / "required.txt",
        ],
        check=True,
    )
    totals = lines(HERE / "physical-summary.txt")
    p.require(
        totals
        == [[10, 78007, 105218, 78077664], [11, 57563, 118473, 260422200], [0, 223593]],
        "all residual obligations",
    )
    return totals


def family_sources():
    jobs = {r[0]: r[1:] for r in lines(HERE / "required.txt")}
    from run import DATA, L12_SHA

    p.require(sha(DATA) == L12_SHA, "upstream outer layer")
    # Use the public dense IDs to decode canonical centre masks independently.
    farids = []
    with DATA.open(encoding="ascii") as f:
        for text in f:
            if text.split()[0].isdigit():
                farids.append(int(text.split()[0]))
    p.require(
        len(farids) == 17470 and farids == sorted(set(farids)), "complete far layer"
    )
    emit(HERE / "far-ids.txt", ((k,) for k in farids))
    subprocess.run(
        [binary("phase1_decode"), HERE / "far-ids.txt", HERE / "far-decoded.txt"],
        check=True,
    )
    decoded = lines(HERE / "far-decoded.txt")
    p.require([r[0] for r in decoded] == farids, "far decoded IDs")
    far = {i: r[1:] for i, r in enumerate(decoded)}
    if FAR.exists():
        p.require(far == {r[0]: r[1:] for r in lines(FAR)}, "all far starts")
    emit(HERE / "all-far.txt", ((i, *x) for i, x in far.items()))
    return {name: (far if val[2] == "far" else jobs) for name, val in FAMILIES.items()}


def atomic_gzip(path, writer):
    temp = path.with_name(path.name + ".new")
    with (
        temp.open("wb") as stream,
        gzip.GzipFile(
            filename="", fileobj=stream, mode="wb", compresslevel=4, mtime=0
        ) as z,
    ):
        writer(z)
    os.replace(temp, path)


def selected(sources):
    short_keys = set(list(sources["short16"])[:20000])
    picked = {}
    finished = {"16": set(), "far": set()}
    for name, (budget, tail, kind, cap, tgt) in FAMILIES.items():
        source = sources[name]
        folder = HERE / FOLDERS.get(name, name)
        if not (folder / "results.txt").is_file():
            continue
        good = {}
        seen = set()
        for row in lines(folder / "results.txt"):
            i, cuts, verdict = row
            p.require(
                i in source
                and i not in seen
                and 0 < cuts <= 1352078
                and verdict in (-1, 0),
                "row result",
            )
            seen.add(i)
            if name == "short16" and i not in short_keys:
                continue
            kind_key = "16" if budget == 16 else "far" if kind == "far" else None
            if verdict or (kind_key and i in finished[kind_key]):
                continue
            if kind_key:
                finished[kind_key].add(i)
            good[i] = [*source[i], cuts]
        if good:
            picked[name] = good
    return picked


def pack_words(picked, dest):
    import shutil

    folder = HERE / "packed"
    folder.mkdir(exist_ok=True)
    files = []
    counts = {}
    for name, rows in picked.items():
        cases = folder / (name + ".cases")
        emit(cases, ((i, *v[:4]) for i, v in rows.items()))
        raw = HERE / FOLDERS.get(name, name)
        blob = folder / (name + ".bin")
        out = subprocess.run(
            [binary("row_archive"), cases, blob, *sorted(raw.glob("prefixes-*.txt"))],
            capture_output=True,
            text=True,
            check=True,
        )
        n, word_count = map(int, out.stdout.split())
        p.require(n == len(rows) and word_count >= n, "packed row/word counts")
        counts[name] = {
            "rows": n,
            "words": word_count,
            "bytes": blob.stat().st_size,
            "sha256": sha(blob),
        }
        files.append((name, blob))

    def write(z):
        z.write(b"4OBTMW2\n")
        for name, blob in files:
            z.write(struct.pack("<BQ", list(FAMILIES).index(name), blob.stat().st_size))
            with blob.open("rb") as inp:
                shutil.copyfileobj(inp, z, 1 << 22)

    atomic_gzip(dest, write)
    return counts


def rows_payload(cases):
    return {k: [[i, *v] for i, v in sorted(rows.items())] for k, rows in cases.items()}


def check_rows(groups, require_sources=False):
    p.require(set(groups) <= set(FAMILIES), "unknown certificate family")
    pool = {k: {} for k in FAMILIES}
    expected = family_sources() if require_sources else None
    for name, rows in groups.items():
        last = -1
        for i, a, b, c, sg, cuts in rows:
            p.require(
                last < i < 4210355
                and all(0 <= v <= p.FULL for v in (a, b, c))
                and a.bit_count() == b.bit_count() == 8
                and not a & b
                and c.bit_count() == 4
                and c & a == c
                and p.norm(b, p.FULL ^ a) == b
                and p.norm(c, a) == c
                and sg in (0, 1)
                and 0 < cuts <= 1352078,
                "physical row shape",
            )
            if expected is not None:
                p.require(
                    expected[name].get(i) == [a, b, c, sg], "physical start differs"
                )
            pool[name][i] = (a, b, c, sg)
            last = i
    winner = {
        i: z for name in ("short16", "long16", "retry16") for i, z in pool[name].items()
    }
    far = {i: z for name in ("far15", "retryfar15") for i, z in pool[name].items()}
    p.require(
        len(winner) == sum(len(pool[n]) for n in ("short16", "long16", "retry16")),
        "overlapping required rows",
    )
    if expected is not None:
        p.require(
            set(winner) == set(expected["long16"]), "incomplete global 52 row cover"
        )
    p.require(
        len(winner) == 223593
        and set(far) <= set(range(17470))
        and len(far) == sum(len(pool[n]) for n in ("far15", "retryfar15")),
        "obligation count",
    )
    return winner, far


def percent(f):
    pc = int(f * 100000000)
    return f"{pc // 1000000}.{pc % 1000000:06d}"


def pilot_gain(pilot51, pilot50):
    import numpy as np

    parts = np.loadtxt(WORK / "parts.txt", dtype="i8")
    ns = parts[:, 7:10]
    starts = np.r_[0, np.cumsum(ns.ravel())[:-1]].reshape(-1, 3)
    positions = np.fromfile(D / "all-axis/root-rows.u32", "<u4")
    old = direct_budgets(prior()["families"])
    output = {}
    for budget, good in ((50, pilot50), (51, pilot51)):
        # Old shorter_coverage charged only directly solved designated rows.
        before = ns.copy()
        oldpos = []
        for i, cost in old.items():
            if cost + 36 > budget:
                continue
            j = int(np.searchsorted(parts[:, 11], i, side="right") - 1)
            side = int(parts[j, 10])
            before[j, side] -= 1
            oldpos.append(starts[j, side] + i - parts[j, 11])
        accepted = np.isin(positions, np.array(sorted(good), dtype="<u4"))
        accepted[np.asarray(oldpos, dtype=np.int64)] = False
        new = np.add.reduceat(accepted.astype("i4"), starts.ravel()).reshape(-1, 3)
        after = before - new
        p.require((after >= 0).all(), "shorter overlapping split flags")
        mass = (before.prod(axis=1) - after.prod(axis=1)) * parts[:, 6]
        output[str(budget)] = {
            str(r): int(mass[parts[:, 5] == r].sum()) for r in (10, 11)
        }
    return output


def outer_ball_bounds():
    # Exact HTM layers 0..15 in Rokicki et al., SIAM J. Discrete Math.
    # 27 (2013), Table 5.1. Higher-layer estimates are not used.
    exact = [
        1,
        18,
        243,
        3240,
        43239,
        574908,
        7618438,
        100803036,
        1332343288,
        17596479795,
        232248063316,
        3063288809012,
        40374425656248,
        531653418284628,
        6989320578825358,
        91365146187124313,
    ]
    group = 43252003274489856000
    balls = {15: sum(exact)}
    # Consecutive turns on one axis commute. If the preceding axis is
    # excluded, a new run has 2*6 one-turn or 2*9 two-turn choices.
    tails = [1, 12]
    for k in range(2, 5):
        tails.append(12 * tails[-1] + 18 * tails[-2])
    ext = [1] + [tails[k] + 3 * tails[k - 1] for k in range(1, 5)]
    for r in range(16, 21):
        cap = sum(ext[: 21 - r])
        previous = balls[r - 1]
        # All remaining states lie in the union of the continuation sets of
        # the r-th shell. For each state there fix one shortest prefix. Any
        # geodesic through it stays geodesic after substituting that prefix.
        balls[r] = previous + (group - previous + cap - 1) // cap
    p.require(
        balls[20] == group and ext == [1, 15, 198, 2646, 35316],
        "geodesic extension capacities",
    )
    return balls


def lower_results(groups, weights=None):
    # Use only all-three-at-12 layouts here. Other layouts with an axis at
    # twelve also benefit, but their overlap with earlier successes varies.
    # The old cap for each census cell is explicit, so no unknown overlap is
    # treated as a fresh positive. All percentages are whole-cube fractions.
    far_count = sum(len(groups.get(k, [])) for k in ("far15", "retryfar15"))
    frontier = read_json(ROOT / "results/coarse_frontier.json")["whole_cube"]
    old = read_json(ROOT / "results/residual_paths.json")["whole_cube"]
    base = {r["budget"]: Fraction(*r["fraction"]) for r in old}
    pilot = {r[0] for r in groups.get("trial15", [])} | {
        r[0] for r in groups.get("trial14", [])
    }
    pilot50 = {r[0] for r in groups.get("trial14", [])}
    # Each real row covers a Cartesian block. Remove split triples previously
    # counted from a direct short row before adding the new union. Both old
    # special 49-step orbits already had a complete 14-step designated axis.
    weight_report = (
        weights
        if weights is not None
        else (pilot_gain(pilot, pilot50) if pilot else {})
    )
    p.require(
        set(weight_report) <= {"50", "51"}
        and all(
            set(c) == {"10", "11"}
            and all(isinstance(n, int) and 0 <= n <= 2654588492 for n in c.values())
            for c in weight_report.values()
        ),
        "pilot gain ledger",
    )
    for budget in (50, 51):
        weights = weight_report.get(str(budget), {})
        caps = {
            str(r): cap
            for r, d, n, cap in frontier[budget - 49]["open_by_coarse_actual_depth"]
            if d == 11
        }
        base[budget] += Fraction(
            sum(n * caps[r] for r, n in weights.items()), CENTRES * MATCHINGS
        )
    count_far = 0
    if far_count == 17470:
        cells = [
            (n, cap)
            for r, d, n, cap in frontier[2]["open_by_coarse_actual_depth"]
            if d == 12
        ]
        p.require(
            frontier[2]["budget"] == 51 and sum(n for n, cap in cells) == 260704,
            "three-far remaining census",
        )
        count_far = sum(n for n, cap in cells)
        base[51] += Fraction(sum(n * cap for n, cap in cells), CENTRES * MATCHINGS)
    base[52] = Fraction(1)
    return {
        "three_far_previously_open_at_51": count_far,
        "new_all_matching_layouts_from_pilots": weight_report,
        "budgets": combine_outer_tails(base),
    }


def combine_outer_tails(base):
    """Sum the guaranteed outer balls against monotone cumulative reduction bounds."""
    # In every H-orbit the left action of a relabelling of the paired wings
    # and corners commutes with any physical word and leaves the centre/
    # matching data and the stage parity invariant. The same reduction word
    # therefore works for the entire fibre, with its outer residual bijective.
    outer = outer_ball_bounds()
    group = outer[20]
    p.require(G4 == CENTRES * MATCHINGS * 4 * group, 'outer fibre multiplicity')
    result = {}
    for budget in (49, 50, 51):
        mixed = Fraction(0)
        slices = []
        for reduced in (29, 30, 31, 32):
            f = base[reduced + 20] - (base[reduced + 19] if reduced > 29 else 0)
            tail = budget - reduced
            size = outer[min(20, tail)]
            p.require(
                0 <= f <= 1 and 0 < size <= group, "nested reductions or short tail"
            )
            mixed += f * Fraction(size, group)
            slices.append([reduced, tail, size])
        visible = mixed * G4
        # A rational lower bound for a cardinality can always be rounded up.
        n = (visible.numerator + visible.denominator - 1) // visible.denominator
        result[str(budget)] = {
            "fraction": [mixed.numerator, mixed.denominator],
            "percent_lower_truncated_6": percent(mixed),
            "visible_states_at_least": n,
            "reduction_only_fraction": [
                base[budget].numerator,
                base[budget].denominator,
            ],
            "outer_ball_lower_by_reduction": slices,
        }
    return result


def make_report(groups, extra):
    p.require(
        any(
            r[:5] == [3518962, 329479, 4884592, 66563, 0]
            for n in ("short16", "long16", "retry16")
            for r in groups.get(n, [])
        ),
        "concrete Lean witness row",
    )
    winner, far = check_rows(groups)
    return {
        "metric": "OBTM",
        "global_upper_bound": 52,
        "reduction_upper_bound": 32,
        "global_51": "open",
        "global_50": "open",
        "global_49": "open",
        "prior_report_sha256": sha(ROOT / "results/residual_paths.json"),
        "kernel_example": {
            "required_row": 3518962,
            "word": [11, 14, 20, 21, 11, 19, 17, 22, 18, 8, 14, 23, 6, 25, 2, 15],
            "theorem": "CoarseFrontier.final_row_cut",
        },
        "residual_partition_orbits": 135570,
        "residual_layouts": 338499864,
        "rows_before_spatial_identification": 223691,
        "distinct_required_rows": len(winner),
        "by_coarse_radius": {
            "10": {
                "partition_orbits": 78007,
                "row_occurrences": 105218,
                "layouts": 78077664,
            },
            "11": {
                "partition_orbits": 57563,
                "row_occurrences": 118473,
                "layouts": 260422200,
            },
        },
        "accepted_families": {k: len(v) for k, v in groups.items()},
        "distinct_far15": len(far),
        "far_axis_raw_rows": 835104 if len(far) == 17470 else None,
        "layouts_with_any_far_axis": 1009442848 if len(far) == 17470 else None,
        "shorter_bounds": extra,
        "whole_cube_52": {"fraction": [1, 1], "visible_positions": G4},
        "downstream_external": {"stage3": 16, "3x3_HTM": 20},
        "trust": "Finite row exhaustion and signed matching checks in external C++ and Python. Lean checks the implication on physical words. No external peer review.",
    }


def publish():
    sources = family_sources()
    cases = selected(sources)
    groups = rows_payload(cases)
    check_rows(groups, True)
    report = make_report(groups, lower_results(groups))
    report["archive_format"] = "4OBTMW2"
    report["word_groups"] = pack_words(cases, ARCHIVE)
    report["word_archive_sha256"] = sha(ARCHIVE)
    report["suffix7_sha256"] = reference_text_sha(DAG / "physical-replay/suffix7.txt")
    report["suffix8_sha256"] = reference_text_sha(HERE / "suffix8.txt")
    report["physical_rows_sha256"] = reference_text_sha(HERE / "physical-rows.txt")
    payload = {"families": groups, "report": report}
    atomic_gzip(
        CERT,
        lambda z: z.write(
            json.dumps(payload, separators=(",", ":"), sort_keys=True).encode("ascii")
        ),
    )
    write_json(REPORT, report)
    return report


def read_and_validate():
    with gzip.open(CERT, "rt", encoding="ascii") as f:
        cert = json.load(f)
    report = read_json(REPORT)
    p.require(
        cert["report"] == report and sha(ARCHIVE) == report["word_archive_sha256"],
        "archive/report integrity",
    )
    base = make_report(
        cert["families"],
        lower_results(
            cert["families"],
            report["shorter_bounds"]["new_all_matching_layouts_from_pilots"],
        ),
    )
    p.require(all(report[k] == v for k, v in base.items()), "global census arithmetic")
    return cert


def short_suffixes(budgets, regenerate=False):
    from audit import CP, EP, SIG
    from research.return_geometry import geometry, sphere_reps
    from terminal_layers import canonical_sphere

    dest = HERE / "suffix-replay"
    dest.mkdir(exist_ok=True, parents=True)
    geometry(GEO)
    p.require(
        lines(GEO)[:36] == [[*a, *b, t] for a, b, t in zip(CP, EP, SIG)],
        "literal turns differ",
    )
    canonical_sphere(write=not TRANS.is_file())
    cases = dest / "sphere3.txt"
    emit(cases, ((3, *x) for x in sphere_reps(3)[3]))
    tables = {}
    for b in sorted(budgets):
        f = dest / f"suffix{b}.txt"
        if regenerate or not f.is_file():
            with (dest / f"suffix{b}.log").open("w") as log:
                subprocess.run(
                    [binary("return_meet"), GEO, str(b), cases, "3", f],
                    check=True,
                    stdout=log,
                )
        tables[b] = f
    return tables


def unpack_groups(cert):
    folder = HERE / "portable-replay"
    folder.mkdir(exist_ok=True, parents=True)
    files = {}
    with gzip.open(ARCHIVE, "rb") as z:
        p.require(z.read(8) == b"4OBTMW2\n", "word archive header")
        while head := z.read(9):
            p.require(len(head) == 9, "truncated group header")
            k, n = struct.unpack("<BQ", head)
            p.require(k < len(FAMILIES), "unrecognized group")
            name = list(FAMILIES)[k]
            ref = cert["report"]["word_groups"].get(name)
            p.require(
                name not in files and ref and ref["bytes"] == n, "word group size"
            )
            blob = folder / (name + ".bin")
            with blob.open("wb") as out:
                while n:
                    buf = z.read(min(1 << 22, n))
                    p.require(buf, "truncated word group")
                    out.write(buf)
                    n -= len(buf)
            p.require(sha(blob) == ref["sha256"], "binary group hash")
            files[name] = blob
    p.require(set(files) == set(cert["families"]), "missing word group")
    return files


def first_archived_row(blob, destination, budget):
    """Copy one complete compact row for the small physical replay."""
    with blob.open("rb") as source, destination.open("wb") as out:
        header = source.read(12)
        p.require(len(header) == 12 and header[:8] == b"4OBROW1\n", "compact row header")
        out.write(header)
        while True:
            marker = source.read(1)
            p.require(len(marker) == 1, "short sample row")
            out.write(marker)
            length = marker[0]
            if length == 255:
                break
            p.require(0 < length <= budget - 3, "sample prefix length")
            word = source.read(length)
            p.require(len(word) == length and all(m < 36 for m in word), "sample turn")
            out.write(word)
    return struct.unpack_from("<I", header, 8)[0]


def replay(cert, workers, mode="all"):
    suffixes = short_suffixes({FAMILIES[k][1] for k in cert["families"]}, True)
    for t, f in suffixes.items():
        p.require(
            reference_text_sha(f) == cert["report"][f"suffix{t}_sha256"],
            "reconstructed suffix table differs",
        )
    blobs = unpack_groups(cert)
    for name, rows in cert["families"].items():
        if mode != "all" and name not in ("short16", "long16", "retry16"):
            continue
        budget, t, *_ = FAMILIES[name]
        blob = blobs[name]
        dest = HERE / ("sample-replay" if mode == "sample" else "portable-replay") / name
        dest.mkdir(parents=True, exist_ok=True)
        if mode == "sample":
            sample = dest / "first-row.bin"
            row_id = first_archived_row(blob, sample, budget)
            rows = [r for r in rows if r[0] == row_id]
            p.require(len(rows) == 1, "sample row absent from census")
            blob = sample
        cases = dest / "cases.txt"
        emit(cases, (r[:5] for r in rows))
        subprocess.run(
            [
                binary("path_cuts"),
                "-",
                GEO,
                TRANS,
                suffixes[t],
                cases,
                str(budget),
                str(t),
                "1",
                "0",
                "1",
                "0",
                str(workers),
                dest,
                blob,
            ],
            check=True,
            env={**os.environ, "CUBE_REVERSE_MATCH_ORDER": "1"},
        )
        expected = [[r[0], r[5], 0] for r in rows]
        p.require(
            sorted(lines(dest / "results.txt")) == expected,
            f"{name}: physical matching replay differs",
        )
        print("replayed", name, len(expected), flush=True)


def search(workers):
    import numpy as np

    census()
    sources = family_sources()
    suffixes = short_suffixes({7, 8})
    root = sources["short16"]
    ids = list(root)
    sample = [ids[i] for i in np.linspace(0, len(ids) - 1, 384, dtype=int)]
    todo = {
        "short16": ids[:20000],
        "long16": ids[20000:],
        "far15": list(sources["far15"]),
        "trial15": sample,
        "trial14": sample,
    }
    for name, (budget, t, kind, cap, goal) in FAMILIES.items():
        if name == "retry16" or name == "retryfar15":
            prev = ("short16", "long16") if name == "retry16" else ("far15",)
            todo[name] = [
                i
                for k in prev
                for i, _, v in lines(HERE / FOLDERS.get(k, k) / "results.txt")
                if v != 0
            ]
        if not todo[name]:
            continue
        cases = HERE / (name + ".cases")
        source = sources[name]
        emit(cases, ((i, *source[i]) for i in todo[name]))
        subprocess.run(
            [
                binary("path_cuts"),
                DIST,
                GEO,
                TRANS,
                suffixes[t],
                cases,
                str(budget),
                str(t),
                str(cap),
                str(3 if name in ("trial14", "retry16", "retryfar15") else 2),
                str(goal),
                "0",
                str(workers),
                HERE / FOLDERS.get(name, name),
            ],
            env={**os.environ, "CUBE_PACK_PREFIXES": "1"},
            check=True,
        )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--search", action="store_true")
    ap.add_argument("--census", action="store_true")
    ap.add_argument("--publish", action="store_true")
    physical = ap.add_mutually_exclusive_group()
    physical.add_argument("--replay", action="store_true", help="check every archived family")
    physical.add_argument("--replay-52", action="store_true", help="check every final 52-turn row")
    physical.add_argument("--sample", action="store_true", help="replay the first archived row of each final 52-turn family")
    ap.add_argument("--workers", type=int, default=12)
    a = ap.parse_args()
    if a.search:
        search(a.workers)
    elif a.census:
        census()
    if a.publish:
        r = publish()
    else:
        cert = read_and_validate()
        r = cert["report"]
        if a.census:
            p.require(reference_text_sha(HERE / "physical-rows.txt") == r["physical_rows_sha256"],
                      "reconstructed physical row inventory differs")
            check_rows(cert["families"], True)
            p.require(
                lower_results(cert["families"]) == r["shorter_bounds"],
                "full lower-budget census differs",
            )
        if a.replay or a.replay_52 or a.sample:
            mode = "sample" if a.sample else ("global" if a.replay_52 else "all")
            replay(cert, a.workers, mode)
    print(
        "OBTM",
        r["global_upper_bound"],
        "required rows",
        r["distinct_required_rows"],
        "far rows at 15",
        r["distinct_far15"],
    )
