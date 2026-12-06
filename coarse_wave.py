"""Propagate universal eight-turn entrances through the enhanced centre graph.
The radius-three scans must have reached a terminal result for every row.
"""

import os
from concurrent.futures import ThreadPoolExecutor
import subprocess
from coarse_frontier import D, GEO, lines, emit
from run import ROOT, BUILD, binary, read_json
from research.seed_wave import DIR
from research.return_geometry import sphere_reps


def run(four=(), rescue=()):
    from research import weighted_entrance
    import numpy as np

    cases = sorted(row for f in (D / "seeds3").glob("*.txt") for row in lines(f))
    assert [r[0] for r in cases] == list(range(406))
    new = [r[0] for r in cases if r[2] == 0]
    work = D / ("wave-rescue" if rescue else ("wave4" if four else "wave"))
    weighted_entrance.run(new, work, four, rescue)
    # Include all previous weighted and explicit flags. New 14-turn coarse
    # route certificates are projected onto their 70 physical first-axis rows.
    from coarse_frontier import far_jobs
    from research.replay import deposit
    from research import phase2 as p

    labelrows = [
        (a, b, deposit(k, a), sg) for _, a, b, sg in far_jobs() for k in p.SPLITS
    ]
    emit(work / "weighted-seeds.txt", labelrows)
    subprocess.run([work / ("index.exe" if os.name == "nt" else "index")], cwd=work, check=True)
    dense = [r[0] for r in lines(work / "weighted-ids.txt")]
    assert len(dense) == 70
    old = np.memmap(DIR / "partition-combined.u8", "u1", mode="r")
    flags = np.memmap(work / "weighted-reach.u8", "u1", mode="r")
    outpath = work / "combined.u8"
    z = np.memmap(outpath, "u1", mode="w+", shape=old.shape)
    for i in range(0, len(z), 1 << 24):
        z[i : i + (1 << 24)] = old[i : i + (1 << 24)] | flags[i : i + (1 << 24)]
    for i in dense:
        z[i // 2] |= np.uint8(7 << (4 * (i % 2)))
    z.flush()
    del z, old, flags

    exe=binary("coarse_census")
    def census(bit):
        with (work / f"census{52 - bit}.txt").open("w") as f:
            subprocess.run(
                [
                    exe,
                    BUILD / "phase1-all-distances.nibble",
                    outpath,
                    str(bit),
                ],
                stdout=f,
                check=True,
            )

    with ThreadPoolExecutor(2) as pool:
        list(pool.map(census, range(4)))


if __name__ == "__main__":
    run()
