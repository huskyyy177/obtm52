"""Reconstruct complete centre/matching obligations for 21 third-sphere rows.
The external nine-plus-fifteen witness words are replayed from all 96 relative
colour frames and parity choices when alternative entries for one lift differ.
"""

from array import array
from collections import defaultdict
import gzip
import json
import os
import subprocess
from coarse_frontier import D, GEO, aligned_inputs, lines, emit
from research import phase2 as p, junction as j
from research.return_geometry import sphere_reps
from research.layout_variants import detail
from stage_rescue import check_word
from run import ROOT, BUILD, binary, read_json, write_json

CERT = ROOT / "certificates/coarse_rescue.json.gz"
REPORT = ROOT / "results/coarse_rescue.json"
VARIANTS = (0, 13, 8, 23, 31, 4, 17)


def obligations(cases, other):
    source = {r[0]: r[6:] for r in cases}
    p.require([r[0] for r in other] == sorted(source), "alternate axes")
    out = {}
    for i, n, *m in other:
        p.require(
            n == len(source[i]) and len(m) == 2 * n, "wrong number of matched masks"
        )
        for rank, a, b in zip(source[i], m[::2], m[1::2]):
            p.require(0 <= a < 1 << 35 and 0 <= b < 1 << 35, "split masks")
            out.update(
                {
                    (i, rank, u, v): None
                    for u in range(35)
                    for v in range(35)
                    if (a >> u) & (b >> v) & 1
                }
            )
    return sorted(out)


def verify(cert):
    level = sphere_reps(3)[3]
    cases = cert["source_cases"]
    other = cert["other_axes"]
    ids = [r[0] for r in cases]
    p.require(len(set(ids)) == len(ids) == 21, "selected rows")
    for i, a, b, c, sign, n, *r in cases:
        p.require(
            (a, b, c, sign) == level[i] and n == len(r) and r == sorted(set(r)),
            "initial shell certificate",
        )
    obs = obligations(cases, other)
    p.require(
        [list(k) for k in obs] == cert["obligations"], "actual full-layout obligations"
    )
    entries = {}
    words = {}
    for i, r, t, *w in cert["entries"]:
        p.require(
            0 < len(w) <= 9
            and all(0 <= m < 36 for m in w)
            and t in VARIANTS
            and (i, r, t) not in entries,
            "entry word",
        )
        entries[i, r, t] = w
    for e, c, *w in cert["stage_words"]:
        p.require((e, c) not in words, "duplicate stage word")
        check_word((e, c), w)
        words[e, c] = w
    used = set()
    fallback = 0
    for i, r, u, v in obs:
        left = set(range(96))
        for t in VARIANTS:
            if (i, r, t) not in entries:
                continue
            ks = detail(level[i], u, v, r, entries[i, r, t])
            p.require(len(ks) == 96, "colour completions")
            good = {k for k in left if ks[k] in words}
            used.update(ks[k] for k in good)
            left -= good
            if not left:
                break
        p.require(not left, "missing physical completion")
        fallback += t != 0
    badset = {i for i, r, u, v in obs}
    return {
        "third_sphere_cases": sorted(ids),
        "uniform_eight_steps_with_choice_of_axis": sorted(set(ids) - badset),
        "uniform_reduction_budget": 24,
        "full_layout_matching_obligations": len(obs),
        "distinct_exception_ranks_with_residual_layouts": len(
            {(i, r) for i, r, u, v in obs}
        ),
        "alternative_entry_obligations": fallback,
        "physical_stage_words": len(words),
        "entry_words": len(entries),
    }


def audit():
    data = json.loads(gzip.decompress(CERT.read_bytes()))
    r = verify(data)
    p.require(r == read_json(REPORT), "coarse rescue report")
    return r


def rebuild(workers):
    from junction import search_program
    from research.stage3_pattern import build
    import numpy as np

    aligned_inputs()
    W = D / "rescue3"
    W.mkdir(exist_ok=True)
    level = sphere_reps(3)[3]
    cases = []
    seedrows = sorted(r for f in (D / "seeds3").glob("*.txt") for r in lines(f))
    p.require(len(seedrows) == 406, "missing third sphere scan")
    chosen = [r for r in seedrows if r[2] and r[1] >= 150000]
    p.require(len(chosen) == 21, "selection size")
    emit(W / "selected.txt", ((0, *level[i]) for i, _, _, _ in chosen))
    subprocess.run(
        [
            binary("return_meet"),
            GEO,
            "8",
            W / "selected.txt",
            "0",
            W / "selected-cuts.txt",
        ],
        check=True,
    )
    h = np.loadtxt(W / "selected-cuts.txt", dtype="u4")
    exe = binary("signed_eliminate")
    for j0, (i, n, _, _) in enumerate(chosen):
        q = h[h[:, 0] == j0]
        p.require(len(q) == n, "different physical cut sphere")
        bits = np.full(1 << 23, 255, "u1")
        bits[q[:, 1]] = q[:, 2]
        bits.tofile(W / "single.u8")
        out = W / f"{i}.u64"
        subprocess.run(
            [exe, W / "single.u8", "8", str(level[i][-1]), str(workers), out],
            check=True,
        )
        r = array("Q")
        r.frombytes(out.read_bytes())
        cases.append([i, *level[i], len(r), *r])
    emit(W / "all-21.txt", cases)
    subprocess.run(
        [
            binary("alternate_matchings"),
            GEO,
            W / "all-21.txt",
            "8",
            str(workers),
            W / "alternate.txt",
        ],
        check=True,
    )
    other = sorted(lines(W / "alternate.txt"))
    obs = obligations(cases, other)
    todo = {u: set(range(96)) for u in obs}
    words = {}
    entries = {}
    table = BUILD / "junction_moves.bin"
    j.write_tables(table)
    pat = BUILD / "stage3-edge.u8"
    if not pat.exists():
        build(pat)
    for var in VARIANTS:
        if not todo:
            break
        jobs = sorted({(i, r) for i, r, _, _ in todo})
        emit(W / "active-jobs.txt", ([i, *level[i], r] for i, r in jobs))
        subprocess.run(
            [
                binary("split_entry"),
                GEO,
                W / "active-jobs.txt",
                "3",
                str(var),
                str(workers),
                W / f"hard-entry{var}.txt",
                "9",
            ],
            check=True,
        )
        ep = {(i, r): w for i, r, *w in lines(W / f"hard-entry{var}.txt")}
        entries.update({(i, r, var): w for (i, r), w in ep.items()})
        ks = {u: detail(level[u[0]], u[2], u[3], u[1], ep[u[:2]]) for u in todo}
        keys = sorted({ks[u][q] for u in todo for q in todo[u]} - words.keys())
        qf = W / f"hard-query{var}.txt"
        emit(qf, ([e, c, 15] for e, c in keys))
        of = W / f"hard-solved{var}.txt"
        with qf.open() as fin, of.open("w") as fout:
            subprocess.run(
                [search_program(), table, "8" if var == 0 else "7"],
                stdin=fin,
                stdout=fout,
                env=os.environ
                | {
                    "CUBE_STAGE_EDGE_PATTERN": str(pat),
                    "OMP_NUM_THREADS": str(workers),
                },
                check=True,
            )
        raw = of.read_text().splitlines()
        p.require(len(raw) == len(keys), "stage search output")
        for key, line in zip(keys, raw):
            kind, n, *w = line.split()
            p.require(kind in ("HIT", "MISS"), "malformed stage result")
            if kind == "HIT":
                words[key] = list(map(int, w))
        for u in list(todo):
            todo[u] = {q for q in todo[u] if ks[u][q] not in words}
            if not todo[u]:
                del todo[u]
    p.require(not todo, "mixed rescue incomplete")
    cert = {
        "source_cases": cases,
        "other_axes": other,
        "obligations": [list(u) for u in obs],
        "entries": [[i, r, t, *w] for (i, r, t), w in sorted(entries.items())],
        "stage_words": [[e, c, *w] for (e, c), w in sorted(words.items())],
    }
    return verify(cert)


if __name__ == "__main__":
    import argparse

    a = argparse.ArgumentParser()
    a.add_argument("--rebuild", action="store_true")
    a.add_argument("--workers", type=int, default=12)
    opts = a.parse_args()
    expected = audit()
    if opts.rebuild:
        p.require(rebuild(opts.workers) == expected, "regenerated rescue differs")
    print(expected)
