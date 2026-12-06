"""Enumerate the physical layouts with three depth-12 axes and their common row cover."""

import argparse
import csv
import gzip
import json
import os
import shutil
import subprocess
from collections import Counter, defaultdict
from itertools import product

from entrance_shells import emit, lines
from partition_cover import (
    DAG,
    DIST,
    GEO,
    HERE,
    TRANS,
    atomic_gzip,
    sha,
    short_suffixes,
    reference_text_sha,
)
from research import phase2 as p
from research.replay import deposit
from research.return_geometry import symmetries
from run import BUILD, DATA, L12_SHA, ROOT, binary, read_json, write_json

WORK = HERE / "three-far"
REPORT = ROOT / "results/three_far.json"
CERT = ROOT / "certificates/three_far_rows.json.gz"
WORDS = ROOT / "certificates/three_far_words.gz"


def inventory():
    p.require(sha(DATA) == L12_SHA, "upstream depth-12 catalogue")
    axes_dir = BUILD / "axes"
    subprocess.run([binary("axis_tail"), DATA, axes_dir], check=True)

    def records(path):
        with path.open(encoding="ascii", newline="") as f:
            reader = csv.reader(f, delimiter="\t")
            next(reader)
            yield from (tuple(map(int, r)) for r in reader)

    actions = [s for s, _ in symmetries()]
    reps = list(records(axes_dir / "representatives.tsv"))
    upstream = list(records(DATA))
    p.require(
        [(k, w) for k, w, *_ in reps] == upstream and len(reps) == 17470,
        "depth-12 row identities",
    )
    lookup = {}
    for i, (_, weight, a, b, c, sg) in enumerate(reps):
        orbit = set()
        for s in actions:
            A = s(a)
            orbit.add((A, p.norm(s(b), p.FULL ^ A), p.norm(s(c), A), sg))
        p.require(
            len(orbit) == weight and all(row not in lookup for row in orbit),
            "spatial orbit",
        )
        lookup.update(dict.fromkeys(orbit, i))
    p.require(len(lookup) == 835104, "fixed-axis raw row total")
    triples = Counter()
    for a, b, c, sg, sa, sb, sc in records(axes_dir / "joint12.tsv"):
        axes = a, b, c
        choices = [
            [
                lookup[
                    (
                        axis,
                        p.norm(axes[(j + 1) % 3], p.FULL ^ axis),
                        deposit(split, axis),
                        sg,
                    )
                ]
                for i, split in enumerate(p.SPLITS)
                if bits >> i & 1
            ]
            for j, (axis, bits) in enumerate(zip(axes, (sa, sb, sc)))
        ]
        triples.update(tuple(sorted(v)) for v in product(*choices))
    p.require(sum(triples.values()) == 268528, "physical split triples")
    return reps, triples


def choose(triples):
    by_id = defaultdict(set)
    for key in triples:
        for row in set(key):
            by_id[row].add(key)
    todo = set(triples)
    picked = []
    while todo:
        row = max(by_id, key=lambda k: (sum(triples[key] for key in by_id[k]), -k))
        removed = set(by_id[row])
        p.require(bool(removed), "uncovered key")
        picked.append(row)
        for key in removed:
            for i in set(key):
                by_id[i].remove(key)
            todo.remove(key)
        del by_id[row]
    return picked


def prepare():
    WORK.mkdir(parents=True, exist_ok=True)
    reps, triples = inventory()
    ids = choose(triples)
    emit(WORK / "cases.txt", ((i, *reps[i][2:]) for i in ids))
    emit(WORK / "triples.txt", ((*k, n) for k, n in sorted(triples.items())))
    print(
        "physical layouts",
        sum(triples.values()),
        "distinct row triples",
        len(triples),
        "designated rows",
        len(ids),
        flush=True,
    )
    return ids


def search(workers):
    prepare()
    cases = lines(WORK / "cases.txt")
    for name, batch, budget, cap in (
        ("probe14", cases[::37], 14, 70000),
        ("all14", [r for j, r in enumerate(cases) if j % 37], 14, 70000),
        ("probe13", cases[::37], 13, 70000),
    ):
        run_search(name, batch, budget, cap, workers)
    missing = {r[0] for r in lines(WORK / "probe13/results.txt") if r[2] < 0}
    if missing:
        run_search(
            "retry13", [r for r in cases if r[0] in missing], 13, 320000, workers
        )


def run_search(name, cases, budget, cap, workers):
    where = WORK / name
    jobs = WORK / (name + ".cases")
    emit(jobs, cases)
    env = {**os.environ, "CUBE_PACK_PREFIXES": "1"}
    if budget == 13:
        seeds = WORK / "counterexample-seeds.txt"
        emit(
            seeds,
            (
                (s, r)
                for s in (0, 1)
                for r in (0, 37, 1067604517, 315542677992, 316234143224)
            ),
        )
        env["CUBE_REJECTION_RANKS"] = str(seeds)
    suffix = short_suffixes({7})[7]
    target = 950000 if name == "retry13" else 980000
    subprocess.run(
        [
            binary("path_cuts"),
            DIST,
            GEO,
            TRANS,
            suffix,
            jobs,
            str(budget),
            str(budget - 9),
            str(cap),
            str(budget - 12),
            str(target),
            "0",
            str(workers),
            where,
        ],
        env=env,
        check=True,
    )


def pack(rows, stem, folders):
    jobs = WORK / (stem + ".cases")
    emit(jobs, (r[:5] for r in rows))
    raw = WORK / (stem + ".bin")
    text = [
        f for folder in folders for f in sorted((WORK / folder).glob("prefixes-*.txt"))
    ]
    output = subprocess.check_output(
        [binary("row_archive"), jobs, raw, *text], text=True
    )
    n, words = map(int, output.split())
    p.require(n == len(rows) and words >= n, "row archive counts")
    return raw, {
        "rows": n,
        "words": words,
        "bytes": raw.stat().st_size,
        "sha256": sha(raw),
    }


def report(data):
    cases = data["cases"]
    keys = set()
    for row in cases:
        i, a, b, c, sg, cuts = row
        p.require(
            0 <= i < 17470
            and i not in keys
            and 0 < cuts <= 1352078
            and sg in (0, 1)
            and a.bit_count() == b.bit_count() == 8
            and a & b == 0
            and c.bit_count() == 4
            and c & a == c,
            "upper-14 case",
        )
        keys.add(i)
    passed = {
        r[0] for section in data["short_cases"] for r in data["short_cases"][section]
    }
    p.require(
        passed <= keys and len(passed) == sum(map(len, data["short_cases"].values())),
        "13-step rows",
    )
    triples = {tuple(row[:3]): row[3] for row in data["triples"]}
    p.require(
        len(triples) == len(data["triples"])
        and all(
            tuple(sorted(t)) == t
            and all(0 <= i < 17470 for i in t)
            and bool(keys.intersection(t))
            and n > 0
            for t, n in triples.items()
        ),
        "joint-triple cover",
    )
    count = sum(triples.values())
    p.require(count == 268528, "three-axis population")
    return {
        "metric": "OBTM",
        "fixed_axis_distance_condition": [12, 12, 12],
        "full_centre_and_wing_sign_layouts": count,
        "row_id_triples": len(triples),
        "certified_rows_at_14": len(keys),
        "entry_bound": 14,
        "reduction_bound": 30,
        "whole_cube_bound_on_branch": 50,
        "certified_rows_at_13": len(passed),
        "layouts_covered_at_49": sum(
            n for t, n in triples.items() if passed.intersection(t)
        ),
        "phase3_bound": 16,
        "outer_bound": 20,
        "global_51": "open",
        "global_50": "open",
    }


def publish():
    reps, triples = inventory()
    required = choose(triples)
    results = lines(WORK / "probe14/results.txt") + lines(WORK / "all14/results.txt")
    p.require(
        len(results) == len(required)
        and {r[0] for r in results} == set(required)
        and all(r[2] == 0 for r in results),
        "whole depth-12 branch still open",
    )
    cuts = {i: n for i, n, _ in results}
    cases = [[i, *reps[i][2:], cuts[i]] for i in required]
    blobs = []
    specs = {}
    path, spec = pack(cases, "joint14", ["probe14", "all14"])
    blobs.append(path)
    specs["joint14"] = spec
    short = {}
    trials = {}
    for name in ("probe13", "retry13"):
        rows = lines(WORK / name / "results.txt")
        p.require(len(rows) == len({r[0] for r in rows}), "duplicate trial row")
        trials[name] = [len(rows), sum(verdict == 0 for _, _, verdict in rows)]
        won = [[i, *reps[i][2:], n] for i, n, v in sorted(rows) if v == 0]
        if won:
            short[name] = won
            path, spec = pack(won, name, [name])
            blobs.append(path)
            specs[name] = spec
    data = {
        "cases": cases,
        "short_cases": short,
        "trials": trials,
        "triples": [[*k, v] for k, v in sorted(triples.items())],
    }
    snapshot = report(data)

    def write_words(z):
        for path in blobs:
            with path.open("rb") as f:
                shutil.copyfileobj(f, z, 1 << 22)

    atomic_gzip(WORDS, write_words)
    snapshot.update(
        {
            "word_groups": specs,
            "packed_words_sha256": sha(WORDS),
            "trials_13": trials,
            "suffix7_sha256": reference_text_sha(DAG / "physical-replay/suffix7.txt"),
        }
    )
    data["report"] = snapshot
    atomic_gzip(
        CERT, lambda z: z.write(json.dumps(data, separators=(",", ":")).encode("ascii"))
    )
    write_json(REPORT, snapshot)
    return snapshot


def check(replay=False, workers=10):
    with gzip.open(CERT, "rt", encoding="ascii") as f:
        data = json.load(f)
    stored = read_json(REPORT)
    p.require(
        stored == data["report"]
        and all(stored[k] == v for k, v in report(data).items())
        and stored["packed_words_sha256"] == sha(WORDS),
        "three-far manifest",
    )
    reps, triples = inventory()
    p.require(
        data["triples"] == [[*key, n] for key, n in sorted(triples.items())]
        and [r[0] for r in data["cases"]] == choose(triples),
        "physical incidence census",
    )
    groups = {"joint14": data["cases"], **data["short_cases"]}
    p.require(
        set(groups) == set(stored["word_groups"])
        and all(
            tuple(row[1:5]) == reps[row[0]][2:]
            for rows in groups.values()
            for row in rows
        ),
        "coordinate bindings",
    )
    if replay:
        WORK.mkdir(parents=True, exist_ok=True)
        suffix = short_suffixes({7}, regenerate=True)[7]
        p.require(reference_text_sha(suffix) == stored["suffix7_sha256"], "fresh suffixes")
        with gzip.open(WORDS, "rb") as z:
            for name, rows in groups.items():
                meta = stored["word_groups"][name]
                raw = WORK / (name + "-replay.bin")
                remain = meta["bytes"]
                with raw.open("wb") as f:
                    while remain:
                        part = z.read(min(1 << 22, remain))
                        p.require(bool(part), "short word archive")
                        f.write(part)
                        remain -= len(part)
                p.require(sha(raw) == meta["sha256"], "group bytes")
                jobs = WORK / (name + "-replay.cases")
                emit(jobs, (r[:5] for r in rows))
                dest = WORK / (name + "-replayed")
                budget = 14 if name == "joint14" else 13
                subprocess.run(
                    [
                        binary("path_cuts"),
                        "-",
                        GEO,
                        TRANS,
                        suffix,
                        jobs,
                        str(budget),
                        str(budget - 9),
                        "1",
                        "0",
                        "1",
                        "0",
                        str(workers),
                        dest,
                        raw,
                    ],
                    check=True,
                    env={**os.environ, "CUBE_REVERSE_MATCH_ORDER": "1"},
                )
                p.require(
                    sorted(lines(dest / "results.txt"))
                    == sorted([r[0], r[5], 0] for r in rows),
                    "physical prefix replay",
                )
                print("replayed", name, len(rows), flush=True)
            p.require(not z.read(1), "trailing words")
    return stored


if __name__ == "__main__":
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument("--prepare", action="store_true")
    a.add_argument("--search", action="store_true")
    a.add_argument("--publish", action="store_true")
    a.add_argument("--replay", action="store_true")
    a.add_argument("--workers", type=int, default=10)
    opts = a.parse_args()
    if opts.prepare:
        prepare()
    elif opts.search:
        search(opts.workers)
    elif opts.publish:
        print(publish())
    else:
        print(check(opts.replay, opts.workers))
