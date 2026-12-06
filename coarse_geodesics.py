"""Evaluate signed coarse-geodesic hit counts on the whole coarse graph.
The table counts distinct action words, not independent wing effects. It is a
candidate selector unless paired with an explicit matching-coverage check.
"""

from pathlib import Path
from math import comb
import subprocess
from coarse_frontier import D
from research.seed_wave import DIR, sources
from run import ROOT, BUILD, binary

KERNEL = r"""
extern "C" __global__ void routes(const DeviceTransition* ts, const uint8_t* ds, const uint32_t* masks, const uint16_t* ranks, const uint32_t* prev, uint32_t* next, unsigned total, unsigned depth, unsigned cap){
    unsigned i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=total)return;unsigned d=ds[i],blk=i/6435,br=i%6435;
    unsigned p0=prev[i*2],p1=prev[i*2+1];if((d&15)==depth || (d>>4)==depth){unsigned v=masks[br];
        for(int m=0;m<27;++m){DeviceTransition tr=ts[blk*36+m];unsigned out=device_transform_local(v,tr.b_destination,16);unsigned k=(unsigned)tr.destination_block*6435+ranks[out];unsigned e=tr.parity_toggle,dd=ds[k];
            if((d&15)==depth && ((dd>>(4*e))&15)==depth-1)p0=min(cap,p0+prev[2*k+e]);
            if((d>>4)==depth && ((dd>>(4*(e^1)))&15)==depth-1)p1=min(cap,p1+prev[2*k+(e^1)]);}}
    next[2*i]=p0;next[2*i+1]=p1;}
"""


def compute():
    import numpy as np, cupy as cp

    host, dev = sources()
    mod = cp.RawModule(code=dev + KERNEL, options=("-std=c++17",))
    kernel = mod.get_function("routes")
    # The logical index is rebuilt from pinned source by research.seed_wave.
    from hashlib import file_digest
    from research.seed_wave import LOGICAL

    with (DIR / "index-logical.bin").open("rb") as f:
        assert file_digest(f, "sha256").hexdigest() == LOGICAL
    tr = cp.asarray(np.fromfile(DIR / "trans", "u1"))
    dist = np.fromfile(D / "distance.u8", "u1")
    assert len(dist) == 15582 * 6435 and np.max(dist & 15) == 11
    masks = np.array([i for i in range(32768) if i.bit_count() == 8], dtype="u4")
    ranks = np.zeros(65536, "u2")
    ranks[masks] = np.arange(6435)
    ranks[masks ^ 65535] = np.arange(6435)
    ds = cp.asarray(dist)
    ms = cp.asarray(masks)
    rs = cp.asarray(ranks)
    pr = cp.zeros((len(dist), 2), "u4")
    nxt = cp.empty_like(pr)
    pr[:, 0] = (ds & 15) == 0
    pr[:, 1] = (ds >> 4) == 0
    for d in range(1, 12):
        kernel(
            ((len(dist) + 255) // 256,),
            (256,),
            (
                tr,
                ds,
                ms,
                rs,
                pr,
                nxt,
                np.uint32(len(dist)),
                np.uint32(d),
                np.uint32(1000000),
            ),
        )
        pr, nxt = nxt, pr
        cp.cuda.Stream.null.synchronize()
    v = pr.get()
    assert v.min() >= 1
    v.tofile(D / "geodesics.u32")
    print(
        [
            (
                d,
                min(
                    int(v[(dist >> (4 * p) & 15) == d, p].min(initial=1000000))
                    for p in (0, 1)
                ),
            )
            for d in range(12)
        ],
        flush=True,
    )


if __name__ == "__main__":
    compute()
