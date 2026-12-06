"""Check remaining physical rows via common centre predecessors and signed matchings.

A propagated list bounds the exceptions for a particular row and physical sign.
Unknown is a separate value. No frequency or random-walk estimate is used.
"""

from array import array
from collections import Counter
from fractions import Fraction
from hashlib import file_digest, sha256
from pathlib import Path
import argparse
import gzip
import json
import struct
import subprocess

from coarse_frontier import D, GEO, matching_rank
from entrance_shells import emit, lines
from matching_global import MATCHINGS
from prefix_ball import CENTRES, G4
from research import phase2 as p
from research.entrance_inventory import unrank
from research.return_geometry import symmetries
from run import BUILD, ROOT, binary, read_json, write_json

DAG = D / "residual-dag"
WORK = D / "wave-rescue"
CERT = ROOT / "certificates/residual_paths.json.gz"
REPORT = ROOT / "results/residual_paths.json"


def sha(path):
    with path.open("rb") as source:
        return file_digest(source, "sha256").hexdigest()


def reference_text_sha(path):
    """Hash numeric ASCII tables in the CRLF encoding of the archived reports."""
    digest = sha256()
    with path.open(encoding="ascii", newline=None) as source:
        for block in iter(lambda: source.read(1 << 20), ""):
            digest.update(block.replace("\n", "\r\n").encode("ascii"))
    return digest.hexdigest()


def raw_seeds(allow_partial=False):
    # Each raw endpoint records the joint action FROM its canonical representative.
    from terminal_layers import canonical_sphere, TRANS

    canonical_sphere()
    frames = {tuple(r[1:5]): (r[5], r[6:]) for r in lines(TRANS)}
    seeds = {}
    for depth, folder in ((3, "miss3-8"), (4, "miss4-9")):
        result = []
        available = set()
        for i, (z, dense) in enumerate(
            struct.iter_unpack("<QQ", (DAG / f"{depth}.nodes").read_bytes())
        ):
            a, bc, sg = z >> 25, (z >> 1) & p.FULL, z & 1
            if depth == 3:
                idx, perm = frames[a, bc & ~a, bc & a, sg]
            else:
                idx, perm = i, range(24)
            f = D / folder / f"{idx}.txt"
            if not f.exists() or (allow_partial and not f.stat().st_size):
                p.require(allow_partial, "incomplete bounded matching tree")
                result.append([i, -1])
                continue
            j, cuts, n, *ranks = map(int, f.read_text(encoding="ascii").split())
            p.require(
                j == idx
                and (n == -1 and not ranks or n == len(ranks) <= 256)
                and ranks == sorted(set(ranks)),
                "miss set shape",
            )
            if n >= 0:
                ranks = sorted(
                    matching_rank([(perm[x], perm[y]) for x, y in unrank(r)])
                    for r in ranks
                )
            result.append([i, n, *ranks])
            available.add(i)
        seeds[depth] = result
    fifth = D / "path-families/five/results.txt"
    if fifth.is_file():
        n = (DAG / "5.nodes").stat().st_size // 16
        result = [[i, -1] for i in range(n)]
        for row in lines(fifth):
            i, _, m, *rr = row
            p.require(
                0 <= i < n and (m == -1 and not rr or m == len(rr)),
                "fifth shell certificate",
            )
            result[i] = [i, m, *rr]
        seeds[5] = result
    return seeds


def run_intersections(rows, directory, workers):
    directory.mkdir(parents=True, exist_ok=True)
    for d, rs in rows.items():
        emit(directory / f"{d}.txt", rs)
    proc = subprocess.run(
        [binary("intersect_dag"), DAG, directory, str(workers), directory],
        text=True,
        capture_output=True,
        check=True,
    )
    return [list(map(int, line.split())) for line in proc.stdout.splitlines()]


def count_rows(sizes, direct=None):
    direct = direct or {}
    roots = array("I")
    roots.frombytes((DAG / "roots.u32").read_bytes())
    p.require(
        len(roots) == 946604 and max(roots) < len(sizes), "wrong physical row ledger"
    )
    old = read_json(ROOT / "results/coarse_frontier.json")["whole_cube"][-1]
    base = {r: (n, cap) for r, _, n, cap in old["open_by_coarse_actual_depth"]}
    counters = {r: Counter() for r in base}
    index = 0
    with (WORK / "parts.txt").open("r", encoding="ascii") as parts:
        for k, line in enumerate(parts):
            i, a, b, c, sg, r, w, na, nb, nc, side, start, n = map(int, line.split())
            p.require(
                i == k
                and start == index
                and (na, nb, nc)[side] == n == min(na, nb, nc)
                and w in (1, 2, 3, 4, 6, 8, 12, 16, 24, 48),
                "partition ledger",
            )
            weight = w * na * nb * nc // n
            for j in range(n):
                val = sizes[roots[start + j]]
                cap = base[r][1]
                if direct.get(start + j, 100) <= 16:
                    val = 0
                cnt = cap if val < 0 else min(cap, val)
                counts = counters[r]
                counts["layouts"] += weight
                counts["uncovered_layouts"] += weight * bool(cnt)
                counts["pairs"] += weight * cnt
                counts["open_rows"] += bool(cnt)
                counts["unknown_rows"] += val < 0
                if not cnt:
                    counts["closed_rows"] += 1
                if val < 0:
                    counts["unknown_layouts"] += weight
                if val > 0:
                    counts["finite_layouts"] += weight
                    counts["finite_pairs"] += weight * cnt
            index += n
    p.require(index == len(roots) and k + 1 == 441326, "partition total")
    missed = 0
    for r, co in counters.items():
        p.require(co["layouts"] == base[r][0], "baseline mismatch")
        missed += co["pairs"]
    f = 1 - Fraction(missed, CENTRES * MATCHINGS)
    states = f * G4
    p.require(
        states.denominator == 1 and f >= Fraction(*old["fraction"]),
        "incorrect refinement",
    )
    k = int(f * 100000000)
    return {
        "by_coarse_radius": {str(r): dict(co) for r, co in counters.items()},
        "budget": 52,
        "fraction": [f.numerator, f.denominator],
        "visible_states_at_least": int(states),
        "percent_lower_truncated_6": f"{k // 1000000}.{k % 1000000:06d}",
    }


def rebuild_diagram():
    from research.return_geometry import geometry

    DAG.mkdir(parents=True, exist_ok=True)
    geometry(GEO)
    emit(
        DAG / "joint-frames.txt",
        (
            [a(1 << j).bit_length() - 1 for a in (c, w) for j in range(24)]
            for c, w in symmetries()
        ),
    )
    subprocess.run(
        [
            binary("residual_dag"),
            BUILD / "phase1-all-distances.nibble",
            GEO,
            WORK / "rows.txt",
            DAG,
            DAG / "joint-frames.txt",
        ],
        check=True,
    )


def sizes_file(directory):
    out = array("i")
    out.frombytes((directory / "11.sizes").read_bytes())
    return out


FAMILIES = {
    "five": (5, 10, 7, 16),
    "entry13": (11, 13, 5, 0),
    "entry13-retry": (11, 13, 5, 0),
    "other13": (11, 13, 5, 0),
    "joint13": (11, 13, 5, 0),
    "entry14": (11, 14, 6, 0),
    "bottleneck14": (11, 14, 6, 0),
    "entry16": (11, 16, 7, 0),
    "priority16-retry": (11, 16, 7, 0),
}
PATHS = D / "path-families"


def select_families(names=FAMILIES):
    groups = {}
    for name in names:
        directory = PATHS / name
        descriptors = {
            "five": "five.txt",
            "other13": "other13.txt",
            "joint13": "joint13.txt",
            "bottleneck14": "bottleneck.txt",
            "entry13-retry": "retry13.txt",
            "entry16": "priority16.txt",
            "priority16-retry": "priority-retry.txt",
        }.get(name, "short-targets.txt")
        cases = {v[0]: v for v in lines(PATHS / descriptors)}
        outcomes = sorted(lines(directory / "results.txt"))
        p.require(
            [r[0] for r in outcomes] == sorted(cases), "incomplete physical batch"
        )
        accepted = []
        for i, count, num, *ranks in outcomes:
            if num < 0 and name != "joint13":
                continue
            p.require(
                (num == len(ranks) or (name == "joint13" and num == -1 and not ranks))
                and count > 0
                and i in cases
                and ranks == sorted(set(ranks)),
                "path family shape",
            )
            accepted.append([*cases[i], count, num, *ranks])
        groups[name] = accepted
    return groups


def write_words(groups, dest=None):
    import os
    import tempfile

    dest = dest or (ROOT / "certificates/residual_prefixes.gz")
    with tempfile.NamedTemporaryFile(
        dir=dest.parent, suffix=".tmp", delete=False
    ) as tmp:
        temp = Path(tmp.name)
        with gzip.GzipFile(
            filename="", fileobj=tmp, mode="wb", compresslevel=4, mtime=0
        ) as out:
            for name, rows in groups.items():
                selected = {r[0] for r in rows}
                seen = set()
                raw = PATHS / name
                files = sorted(raw.glob("prefixes-*.txt"))
                if files:
                    for f in files:
                        with f.open("rb") as src:
                            for line in src:
                                i = int(line.split(maxsplit=1)[0])
                                if i in selected:
                                    out.write(
                                        name.encode() + b" " + line.strip() + b"\n"
                                    )
                                    seen.add(i)
                else:
                    for i in sorted(selected):
                        with (raw / f"{i}.words").open("rb") as src:
                            for line in src:
                                out.write(
                                    f"{name} {i} ".encode() + line.strip() + b"\n"
                                )
                                seen.add(i)
                p.require(seen == selected, "missing prefix evidence")
    os.replace(temp, dest)
    return sha(dest)


def verify_joint_triples(cert):
    from itertools import product

    fs = cert["families"]
    ge = cert["orbit_open"]
    sidegood = {r[0] for r in fs["other13"] if r[6] == 0}
    first = [n for n in range(404787, 404820) if direct_budgets(fs).get(n, 100) > 13]
    other = [[35 * k + i for i in ge[k] if 35 * k + i not in sidegood] for k in (1, 2)]
    expected = [[i, *q] for i, q in enumerate(product(first, *other))]
    p.require(expected == cert["joint_triples"], "joint layout obligations")
    rows = cert["joint_verdicts"]
    p.require(
        [r[0] for r in rows] == list(range(len(expected)))
        and all(r[1] > 0 and r[2] in (0, 1) and 0 <= r[3] < MATCHINGS for r in rows),
        "joint verdict shape",
    )
    return 48 * sum(r[2] == 0 for r in rows)


def replay_words(cert, workers, archive=None):
    import os
    from contextlib import ExitStack
    from research.return_geometry import geometry
    from terminal_layers import TRANS, canonical_sphere

    folder = DAG / "physical-replay"
    folder.mkdir(parents=True, exist_ok=True)
    geometry(GEO)
    canonical_sphere(write=not TRANS.is_file())
    # Recompute from all physical turns independently of search-generated tables.
    from research.return_geometry import sphere_reps

    raw = folder / "sphere3.txt"
    emit(raw, ((3, *v) for v in sphere_reps(3)[3]))
    cuts = folder / "suffix7.txt"
    with (folder / "suffix.log").open("w") as log:
        subprocess.run(
            [binary("return_meet"), GEO, "7", raw, "3", cuts], check=True, stdout=log
        )
    archive = archive or (ROOT / "certificates/residual_prefixes.gz")
    p.require(sha(archive) == cert["prefix_sha256"], "portable prefix archive")
    with ExitStack() as stack:
        output = {
            k: stack.enter_context((folder / f"{k}.words").open("wb"))
            for k in cert["families"]
        }
        with gzip.open(archive, "rb") as src:
            for line in src:
                k, record = line.split(b" ", 1)
                output[k.decode()].write(record)
    for name, rows in cert["families"].items():
        level, budget, tail, limit = FAMILIES[name]
        if not rows:
            continue
        cases = folder / f"{name}.cases"
        emit(cases, (r[:5] for r in rows))
        # The C++ checker streams contiguous rows in batches of at most workers.
        place = folder / name
        subprocess.run(
            [
                binary("path_cuts"),
                "-",
                GEO,
                TRANS,
                cuts,
                cases,
                str(budget),
                str(tail),
                "1",
                "0",
                "1",
                str(limit),
                str(workers),
                place,
                folder / f"{name}.words",
            ],
            env={**os.environ, "CUBE_SAVE_CUT_BITS": "1"}
            if name == "joint13"
            else None,
            check=True,
        )
        p.require(
            sorted(lines(place / "results.txt")) == [[r[0], *r[5:]] for r in rows],
            "direct physical replay differs",
        )

    if "joint_triples" in cert:
        verify_joint_triples(cert)
        cases = folder / "joint-triples.txt"
        verdict = folder / "joint-verdicts.txt"
        emit(cases, cert["joint_triples"])
        subprocess.run(
            [
                binary("join_axes"),
                folder / "joint13",
                cases,
                "1",
                str(workers),
                verdict,
            ],
            check=True,
        )
        p.require(
            sorted(lines(verdict)) == cert["joint_verdicts"],
            "physical three-axis union replay",
        )


def seeds_from_certificate(cert):
    out = {}
    for depth, rows in cert["small_complements"].items():
        d = int(depth)
        n = (DAG / f"{d}.nodes").stat().st_size // 16
        base = [[i, -1] for i in range(n)]
        for i, count, *r in rows:
            p.require(
                base[i][1] == -1
                and count == len(r)
                and r == sorted(set(r))
                and all(0 <= a < MATCHINGS for a in r),
                "matching upper set",
            )
            base[i] = [i, count, *r]
        out[d] = base
    return out


def moment_caps(hist):
    from matching_global import pair_lower
    from terminal_layers import TRANS

    order = lines(D / "map-sphere3.txt")
    frames = {tuple(r[1:5]): r[5] for r in lines(TRANS)}
    table = {}
    for row in hist:
        i, n, *counts = row
        p.require(
            len(counts) == 13 and sum(counts) == n * (n - 1) // 2 and counts[-1] == 0,
            "physical incidence moments",
        )
        table[order[i][0]] = MATCHINGS - pair_lower(n, counts)
    p.require(len(table) == 406, "moment source rows")
    vals = []
    for x, _ in struct.iter_unpack("<QQ", (DAG / "3.nodes").read_bytes()):
        a = x >> 25
        bc = (x >> 1) & p.FULL
        key = (a, bc & ~a, bc & a, x & 1)
        vals.append(table[frames[key]])
    return vals


def seed_lengths(folder, out, hist):
    import numpy as np

    moment = np.array(moment_caps(hist), dtype="i8")
    palette = set(int(v) for v in moment)
    for d in range(3, 12):
        sz = np.fromfile(folder / f"{d}.sizes", "<i4")
        palette.update(int(v) for v in np.unique(sz) if v >= 0)
    palette = np.array(sorted(palette), dtype="i8")
    np.savetxt(out / "size-values.txt", palette, fmt="%d")
    for d in range(3, 12):
        ids = np.memmap(DAG / f"{d}.nodes", mode="r", dtype="<u8").reshape(-1, 2)[:, 1]
        sz = np.fromfile(folder / f"{d}.sizes", "<i4").astype("i8")
        if d == 3:
            sz = np.where(sz < 0, moment, np.minimum(sz, moment))
        ii = np.flatnonzero(sz >= 0)
        code = np.searchsorted(palette, sz[ii]).astype("u8")
        np.savetxt(out / f"{d}.dense", np.stack([ids[ii], code], axis=1), fmt="%d")


def compute_axis_sizes(folder, workers, hist):
    allaxes = D / "all-axis"
    allaxes.mkdir(exist_ok=True)
    seed_lengths(folder, allaxes, hist)
    subprocess.run(
        [
            binary("residual_sizes"),
            BUILD / "phase1-all-distances.nibble",
            WORK / "combined.u8",
            GEO,
            WORK / "parts.txt",
            allaxes,
            allaxes,
            str(workers),
        ],
        check=True,
    )


def replay_all_axes(cert, workers):
    folder = DAG / "earlier-intersections"
    run_intersections(
        seeds_from_certificate({"small_complements": cert["axis_seeds"]}),
        folder,
        workers,
    )
    allaxes = D / "all-axis"
    compute_axis_sizes(folder, workers, cert["cut_prefix_moments"])
    p.require(
        sha(allaxes / "all-axis.sizes") == cert["axis_sizes_sha256"],
        "other axis bound mismatch",
    )


def all_axis_count(designated, direct):
    import numpy as np

    allaxes = D / "all-axis"
    caps = np.fromfile(allaxes / "all-axis.sizes", "<i8")
    positions = np.fromfile(allaxes / "root-rows.u32", "<u4")
    caps = caps[positions]
    infinity = MATCHINGS + 1
    caps[caps < 0] = infinity
    parts = np.loadtxt(WORK / "parts.txt", dtype="i8")
    chosen = np.asarray(designated)[np.fromfile(DAG / "roots.u32", "<u4")].astype("i8")
    chosen[chosen < 0] = infinity
    for i, b in direct.items():
        if b <= 16:
            chosen[i] = 0
    start = np.cumsum(np.r_[0, parts[:-1, 7:10].sum(axis=1)])
    ns = parts[:, 7:10]
    jumps = np.column_stack([start, start + ns[:, 0], start + ns[:, 0] + ns[:, 1]])
    ix = jumps[np.arange(len(parts)), parts[:, 10]]
    p.require(
        np.all(parts[:, 12] == ns[np.arange(len(parts)), parts[:, 10]])
        and sum(parts[:, 12]) == len(chosen),
        "chosen axes",
    )
    slot = np.repeat(ix - parts[:, 11], parts[:, 12]) + np.arange(len(chosen))
    caps[slot] = np.minimum(caps[slot], chosen)
    base = read_json(ROOT / "results/coarse_frontier.json")["whole_cube"][-1]
    by = {
        r: {"layouts": n, "cap": v, "pairs": 0}
        for r, _, n, v in base["open_by_coarse_actual_depth"]
    }
    # Clamp each row to the matching bound already proved for its physical partition.
    fallback = np.where(parts[:, 5] == 10, by[10]["cap"], by[11]["cap"])
    caps = np.minimum(caps, np.repeat(fallback, ns.sum(axis=1)))
    levels = sorted(int(x) for x in np.unique(caps) if x > 0)

    def mass_above(t):
        count = np.add.reduceat((caps > t).astype("i4"), jumps.reshape(-1)).reshape(
            -1, 3
        )
        w = count.prod(axis=1) * parts[:, 6]
        return {r: int(w[parts[:, 5] == r].sum()) for r in by}

    # Audit threshold grouping and disjoint-axis indexing by explicitly
    # enumerating physical split triples in large and evenly spaced orbits.
    from itertools import product

    test_indices = np.unique(
        np.r_[
            np.linspace(0, len(parts) - 1, 20, dtype=int),
            np.argsort(-(parts[:, 6] * ns.prod(axis=1)))[:4],
        ]
    )
    for i in test_indices:
        axes = [
            caps[offset : offset + length].tolist()
            for offset, length in zip(jumps[i], ns[i])
        ]
        actual = sum(min(x) for x in product(*axes))
        local = sorted({n for row in axes for n in row if n > 0})
        prev = 0
        total = 0
        for high in local:
            a, b, c = (sum(n > prev for n in row) for row in axes)
            total += (high - prev) * a * b * c
            prev = high
        p.require(
            total == actual, "explicit split triples disagree with threshold census"
        )
    for lower, upper in zip([0] + levels, levels):
        mass = mass_above(lower)
        for r, co in by.items():
            co["pairs"] += mass[r] * (upper - lower)
    for r, co in by.items():
        co["uncovered_layouts"] = mass_above(0)[r]
        co["layouts_at_old_matching_cap"] = mass_above(co["cap"] - 1)[r]
    missed = sum(co["pairs"] for co in by.values())
    fraction = 1 - Fraction(missed, CENTRES * MATCHINGS)
    states = G4 * fraction
    p.require(states.denominator == 1, "fractional visible state count")
    pc = int(fraction * 100000000)
    return {
        "budget": 52,
        "by_coarse_radius": {str(k): v for k, v in by.items()},
        "fraction": [fraction.numerator, fraction.denominator],
        "visible_states_at_least": int(states),
        "percent_lower_truncated_6": f"{pc // 1000000}.{pc % 1000000:06d}",
    }


def direct_budgets(groups):
    result = {}
    for name, rows in groups.items():
        depth, budget, tail, limit = FAMILIES[name]
        if depth == 11 and name not in ("other13", "joint13"):
            for r in rows:
                if r[6] == 0:
                    result[r[0]] = min(budget, result.get(r[0], 100))
    return result


def open_orbit_splits():
    import numpy as np
    from research.replay import deposit

    part = np.loadtxt(WORK / "parts.txt", dtype="i8")[205960]
    axes = tuple(map(int, part[1:4]))
    sg = int(part[4])
    out = D / "all-axis/one-orbit.txt"
    rows = []
    for side, a in enumerate(axes):
        b = p.norm(axes[(side + 1) % 3], p.FULL ^ a)
        rows.extend(
            (35 * side + k, a, b, deposit(h, a), sg) for k, h in enumerate(p.SPLITS)
        )
    emit(out, rows)
    # The independent dense index used by the labelled diagram verifies every raw projection.
    dest = D / "all-axis/orbit-identifiers.txt"
    subprocess.run(
        [
            binary("orbit_flags"),
            BUILD / "phase1-all-distances.nibble",
            WORK / "combined.u8",
            out,
            dest,
        ],
        check=True,
    )
    ans = [[] for _ in axes]
    for row, d, flag in lines(dest):
        if d == 11 and not flag:
            ans[row // 35].append(row % 35)
    p.require([len(x) for x in ans] == list(part[7:10]), "explicit orbit splits")
    return ans


def extra_axes_49(groups):
    # The heaviest residual orbit uses the first axis. Enumerate membership
    # of the other two successful 13-move families in its BEFORE-52 flags.
    import numpy as np

    table = groups.get("other13", [])
    if not table:
        return 0
    parts = np.loadtxt(WORK / "parts.txt", dtype="i8")
    part = parts[205960]
    axes = tuple(int(n) for n in part[1:4])
    p.require(tuple(part[7:10]) == (33, 33, 34) and part[10] == 0, "target orbit")
    flagged = groups.get("_orbit_open")
    if flagged is None:
        return 0
    successes = {r[0] for r in table if r[6] == 0}
    b, c = (sum((35 * axis + k) in successes for k in flagged[axis]) for axis in (1, 2))
    selected = direct_budgets({k: v for k, v in groups.items() if k != "_orbit_open"})
    full0 = sum(
        1
        for i in range(int(part[11]), int(part[11] + part[12]))
        if selected.get(i, 100) <= 13
    )
    return (
        int(part[6])
        * (len(flagged[0]) - full0)
        * (
            len(flagged[1]) * len(flagged[2])
            - (len(flagged[1]) - b) * (len(flagged[2]) - c)
        )
    )


def validate_direct_sources(groups):
    from research.replay import deposit

    chosen = direct_budgets(groups)
    wanted = set(chosen) | {r[0] for r in groups.get("joint13", []) if r[0] >= 105}
    expected = {}
    with (WORK / "rows.txt").open("r", encoding="ascii") as f:
        for i, line in enumerate(f):
            if i in wanted:
                expected[i] = list(map(int, line.split()))
    nodes = (DAG / "5.nodes").read_bytes()
    for name, rs in groups.items():
        for row in rs:
            i, a, b, c, sg = row[:5]
            if name == "five":
                x = struct.unpack_from("<Q", nodes, i * 16)[0]
                p.require((a << 25) | ((b | c) << 1) | sg == x, "fifth row frame")
            elif name == "other13" or (name == "joint13" and i < 105):
                side, k = divmod(i, 35)
                axes = (201479, 2917480, 13658256)
                aa = axes[side]
                bb = p.norm(axes[(side + 1) % 3], p.FULL ^ aa)
                p.require(
                    (a, b, c, sg) == (aa, bb, deposit(p.SPLITS[k], aa), 1),
                    "other-axis physical indexing",
                )
            else:
                p.require(
                    expected.get(i) == row[:5],
                    "direct source differs from residual manifest",
                )
    return True


def audit_flag_nesting():
    import numpy as np

    data = np.memmap(WORK / "combined.u8", "u1", mode="r")
    invalid = np.array(
        [
            ((v >> 4) not in (0, 1, 3, 7, 15) or (v & 15) not in (0, 1, 3, 7, 15))
            for v in range(256)
        ],
        dtype=bool,
    )
    bad = 0
    for i in range(0, len(data), 1 << 24):
        bad += int(np.count_nonzero(invalid[data[i : i + (1 << 24)]]))
    p.require(not bad, "short-budget flags failed nesting")
    return len(data)


def shorter_coverage(direct, extra49=0):
    import numpy as np

    parts = np.loadtxt(WORK / "parts.txt", dtype="i8")
    baseline = read_json(ROOT / "results/coarse_frontier.json")["whole_cube"]
    out = []
    for row in baseline[:-1]:
        budget = row["budget"]
        caps = {r: c for r, d, n, c in row["open_by_coarse_actual_depth"] if d == 11}
        added = {10: 0, 11: 0}
        for i, entry in direct.items():
            if entry + 36 > budget:
                continue
            j = int(np.searchsorted(parts[:, 11], i, side="right")) - 1
            t = parts[j]
            r = int(t[5])
            weight = int(t[6] * t[7] * t[8] * t[9] // t[12])
            added[r] += weight
        if budget == 49:
            added[11] += extra49
        # These triples were unflagged at 52 and hence also at smaller budgets.
        # Optimisations for the other budgets already present in the original census are nested.
        f = Fraction(*row["fraction"]) + Fraction(
            sum(n * caps[r] for r, n in added.items()), CENTRES * MATCHINGS
        )
        pc = int(f * 100000000)
        states = f * G4
        p.require(states.denominator == 1, "whole cube completions")
        out.append(
            {
                "budget": budget,
                "added_uniform_layouts": {str(k): n for k, n in added.items()},
                "fraction": [f.numerator, f.denominator],
                "visible_states_at_least": int(states),
                "percent_lower_truncated_6": f"{pc // 1000000}.{pc % 1000000:06d}",
            }
        )
    return out


def finite_snapshot(folder):
    return {
        str(d): [r for r in lines(folder / f"{d}.txt") if r[1] >= 0]
        for d in (3, 4, 5)
        if (folder / f"{d}.txt").exists()
    }


def audit_physical_edges():
    import numpy as np
    from research.return_geometry import move

    frames = lines(DAG / "joint-frames.txt")
    perms = np.fromfile(DAG / "wing-pulls.u8", "u1").reshape(1728, 24)
    syms = symmetries()
    expected = [
        [g(1 << j).bit_length() - 1 for g in (a, b) for j in range(24)] for a, b in syms
    ]
    p.require(frames == expected, "geometric frames")
    for i, frame in enumerate(frames):
        for m in range(36):
            out = [frame[24 + j] for j in p.WP[m]]
            p.require(
                [out.index(j) for j in range(24)] == perms[36 * i + m].tolist(),
                "wing transport direction",
            )

    def unpack(x):
        a = x >> 25
        bc = (x >> 1) & p.FULL
        return (a, bc & ~a, bc & a, x & 1)

    checked = 0
    for d in range(4, 12):
        src = np.memmap(DAG / f"{d}.nodes", "<u8", mode="r").reshape(-1, 2)
        dest = np.memmap(DAG / f"{d - 1}.nodes", "<u8", mode="r").reshape(-1, 2)
        off = np.memmap(DAG / f"{d}.offsets", "<u4", mode="r")
        edges = np.memmap(DAG / f"{d}.parents", "<u4", mode="r")
        turns = np.memmap(DAG / f"{d}.turns", "<u2", mode="r")
        for i in np.linspace(0, len(src) - 1, 129, dtype="i8"):
            x = unpack(int(src[i, 0]))
            for pos in range(off[i], off[i + 1]):
                sym, m = divmod(int(turns[pos]), 36)
                a, b, c, sg = move(x, m)
                f = syms[sym][0]
                a = f(a)
                y = a, p.norm(f(b), p.FULL ^ a), p.norm(f(c), a), sg
                p.require(y == unpack(int(dest[edges[pos], 0])), "physical edge frame")
                checked += 1
    return checked


def weak_trial():
    results = lines(PATHS / "entry12-audit/results.txt")
    witness = {
        i: r
        for f in (PATHS / "entry12-audit").glob("misses-*.txt")
        for i, r in lines(f)
    }
    p.require(
        sorted(x[0] for x in results) == sorted(witness)
        and all(x[2] == -1 for x in results),
        "twelve-move family checks",
    )
    return [[i, c, witness[i]] for i, c, _ in sorted(results)]


def make_report(cert, sizes):
    validate_direct_sources(cert["families"])
    direct = direct_budgets(cert["families"])
    fixed = count_rows(sizes, direct)
    axes = all_axis_count(sizes, direct)
    p.require(
        Fraction(*axes["fraction"]) >= Fraction(*fixed["fraction"]),
        "three-axis transfer",
    )
    additional = extra_axes_49({**cert["families"], "_orbit_open": cert["orbit_open"]})
    joint = verify_joint_triples(cert)
    budget_rows = shorter_coverage(direct, additional + joint) + [axes]
    totals = {}
    for name, rows in cert["families"].items():
        totals[name] = {
            "complete": len(rows),
            "zero": sum(r[6] == 0 for r in rows),
            "finite_nonempty": sum(r[6] > 0 for r in rows),
        }
    roots = cert["propagation"][-1]
    import numpy as np

    parts = np.loadtxt(WORK / "parts.txt", dtype="i8")
    part_ids = np.argsort(-parts[:, 6:10].prod(axis=1))[:2]
    largest = []
    for j in part_ids:
        v = parts[j]
        i, a, b, c, sg, r, w, n0, n1, n2, side, first, n = map(int, v)
        first_rows = range(first, first + n)
        levels = [direct.get(idx, 99) for idx in first_rows]
        other_misses = None
        if i == 205960:
            successes = {row[0] for row in cert["families"]["other13"] if row[6] == 0}
            p.require(all(35 <= q < 105 for q in successes), "other axis trial indices")
            other_misses = [
                35 - sum(35 * side <= q < 35 * (side + 1) for q in successes)
                for side in (1, 2)
            ]
        largest.append(
            {
                "orbit": i,
                "sets": [a, b, c],
                "wing_sign": sg,
                "orbit_size": w,
                "open_splits": [n0, n1, n2],
                "axis": side,
                "least_uniform_entry_from_these_words": max(levels),
                "designated_open_splits_without_entry13": sum(k > 13 for k in levels),
                "other_axes_open_splits_out_of_all_35_at_13": other_misses,
                "layouts_in_prior_residue": w * n0 * n1 * n2,
            }
        )
    return {
        "metric": "OBTM",
        "global_52": "open"
        if axes["fraction"][0] != axes["fraction"][1]
        else "complete under published stage bounds",
        "global_51": "open",
        "global_50": "open",
        "global_49": "open",
        "previous_fixed_axis_rows": 946604,
        "distinct_root_vertices": roots[1],
        "spatially_labelled_edges": sum(
            (DAG / f"{d}.turns").stat().st_size // 2 for d in range(4, 12)
        ),
        "all_axis_fixed_rows": 4215053,
        "independently_sampled_edges": cert["physical_edges_checked"],
        "physical_wing_actions_checked": 1728,
        "two_largest_orbits": largest,
        "selected_families": totals,
        "joint_13_triples_checked": len(cert["joint_triples"]),
        "joint_13_triples_closed": joint // 48,
        "restricted_12_turn_families": len(cert["restricted_twelve_turn_trial"]),
        "third_shell_nonempty_small_lists": sum(
            v[1] > 0 for v in cert["small_complements"]["3"]
        ),
        "fourth_shell_nonempty_small_lists": sum(
            v[1] > 0 for v in cert["small_complements"]["4"]
        ),
        "third_shell_moment_seeds": len(cert["cut_prefix_moments"]),
        "propagation_by_depth": cert["propagation"],
        "designated_axis_52": fixed,
        "whole_cube": budget_rows,
    }


def publish(workers):
    families = select_families()
    rows = raw_seeds()
    folder = DAG / "propagated"
    history = run_intersections(rows, folder, workers)
    hist = sorted(lines(D / "all-axis/moment-hist.txt"))
    compute_axis_sizes(folder, workers, hist)
    p.require(all(len(rows[d]) > 0 for d in (3, 4, 5)), "required seed levels")
    cert = {
        "cut_prefix_moments": hist,
        "nested_coverage_bytes_checked": audit_flag_nesting(),
        "orbit_open": open_orbit_splits(),
        "joint_triples": lines(PATHS / "triple13.txt"),
        "joint_verdicts": sorted(lines(PATHS / "triple13-results.txt")),
        "format": 1,
        "rows_sha256": reference_text_sha(WORK / "rows.txt"),
        "distance_table_sha256": sha(BUILD / "phase1-all-distances.nibble"),
        "parts_sha256": reference_text_sha(WORK / "parts.txt"),
        "families": families,
        "restricted_twelve_turn_trial": weak_trial(),
        "prefix_sha256": write_words(families),
        "small_complements": finite_snapshot(folder),
        "axis_seeds": finite_snapshot(folder),
        "axis_sizes_sha256": sha(D / "all-axis/all-axis.sizes"),
        "propagation": history,
        "final_sizes_sha256": sha(folder / "11.sizes"),
        "physical_edges_checked": audit_physical_edges(),
    }
    report = make_report(cert, sizes_file(folder))
    cert["report"] = report
    CERT.write_bytes(
        gzip.compress(
            (json.dumps(cert, separators=(",", ":")) + "\n").encode("ascii"), mtime=0
        )
    )
    write_json(REPORT, report)
    return report


def check_portable(cert):
    from terminal_layers import MATCHINGS

    r = cert["report"]
    prior = read_json(ROOT / "results/coarse_frontier.json")["whole_cube"]
    p.require(
        cert["format"] == 1
        and r == read_json(REPORT)
        and sha(ROOT / "certificates/residual_prefixes.gz") == cert["prefix_sha256"],
        "report or compressed word corruption",
    )
    for i, row in enumerate(r["whole_cube"]):
        f = Fraction(*row["fraction"])
        pc = int(f * 100000000)
        p.require(
            row["budget"] == 49 + i
            and f >= Fraction(*prior[i]["fraction"])
            and 0 < f <= 1
            and f * G4 == row["visible_states_at_least"]
            and row["percent_lower_truncated_6"]
            == f"{pc // 1000000}.{pc % 1000000:06d}",
            "coverage fractions",
        )
    miss = sum(x["pairs"] for x in r["whole_cube"][-1]["by_coarse_radius"].values())
    p.require(
        Fraction(*r["whole_cube"][-1]["fraction"])
        == 1 - Fraction(miss, CENTRES * MATCHINGS),
        "three-axis residue",
    )
    p.require(
        r["global_52"] == ("open" if miss else "complete under published stage bounds"),
        "global status",
    )
    p.require(
        cert["distance_table_sha256"]
        == "c7dc31621c3b6b398bd223dd5cd768d11d510eafcab10375900309dbe4b771c2"
        and cert["nested_coverage_bytes_checked"] == 3451245855,
        "upstream signed table or nested coverage flags",
    )
    p.require(
        verify_joint_triples(cert) == 48 * r["joint_13_triples_closed"],
        "joint count summary",
    )
    return r


def rebuild_small(workers):
    from coarse_frontier import ensure_seeds

    src = BUILD / "entrance-proof"
    order = D / "map-sphere3.txt"
    if not order.exists():
        ensure_seeds(workers)
    subprocess.run(
        [
            binary("bounded_shell"),
            src / "moment-three-cuts.txt",
            order,
            "8",
            "256",
            str(workers),
            D / "miss3-8",
        ],
        check=True,
    )
    xs = struct.iter_unpack("<QQ", (DAG / "4.nodes").read_bytes())
    rows = (
        (
            i,
            x >> 25,
            ((x >> 1) & p.FULL) & ~(x >> 25),
            ((x >> 1) & p.FULL) & (x >> 25),
            x & 1,
        )
        for i, (x, k) in enumerate(xs)
    )
    emit(DAG / "shell4-cases.txt", rows)
    subprocess.run(
        [
            binary("sphere_metric"),
            GEO,
            DAG / "shell4-cases.txt",
            "9",
            str(workers),
            D / "miss4-9",
            "256",
        ],
        check=True,
    )


if __name__ == "__main__":
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument("--diagram", action="store_true")
    a.add_argument("--trees", action="store_true")
    a.add_argument("--replay", action="store_true")
    a.add_argument("--all-axes", action="store_true")
    a.add_argument("--publish", action="store_true")
    a.add_argument("--workers", type=int, default=12)
    a.add_argument("--words", action="store_true")
    opts = a.parse_args()
    if opts.diagram:
        rebuild_diagram()
    if opts.trees:
        rebuild_small(opts.workers)
        moment_dir = D / "all-axis"
        moment_dir.mkdir(exist_ok=True)
        subprocess.run(
            [
                binary("prefix_moments"),
                BUILD / "entrance-proof/moment-three-cuts.txt",
                "14000",
                str(opts.workers),
                moment_dir / "moment-hist.txt",
            ],
            check=True,
        )
    if opts.publish:
        r = publish(opts.workers)
    else:
        cert = json.loads(gzip.decompress(CERT.read_bytes()))
        r = check_portable(cert)
        if opts.trees:
            p.require(
                sorted(lines(D / "all-axis/moment-hist.txt"))
                == cert["cut_prefix_moments"],
                "incidence moments differ",
            )
            actual = raw_seeds()
            for d in (3, 4):
                expected = [r for r in actual[d] if r[1] >= 0]
                p.require(
                    expected == cert["small_complements"][str(d)],
                    "small complement rebuild",
                )
        if opts.words:
            replay_words(cert, opts.workers)
        if opts.all_axes:
            replay_all_axes(cert, opts.workers)
        if opts.replay or opts.all_axes:
            p.require(
                reference_text_sha(WORK / "parts.txt") == cert["parts_sha256"]
                and reference_text_sha(WORK / "rows.txt") == cert["rows_sha256"],
                "physical source manifest",
            )
            folder = DAG / "replay-certificate"
            history = run_intersections(
                seeds_from_certificate(cert), folder, opts.workers
            )
            p.require(
                cert["propagation"] == history
                and sha(folder / "11.sizes") == cert["final_sizes_sha256"]
                and sha(D / "all-axis/all-axis.sizes") == cert["axis_sizes_sha256"],
                "propagation replay",
            )
            p.require(
                make_report(cert, sizes_file(folder)) == r, "weighted census replay"
            )
    print([(v["budget"], v["percent_lower_truncated_6"]) for v in r["whole_cube"]])
