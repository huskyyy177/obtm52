"""Stage-3 coordinates generated from the physical slot geometry (no distance tables)."""
from __future__ import annotations

from math import factorial
from . import interface as geom, phase2 as slots

FEM = (0, 2, 4, 6, 1, 3, 7, 5, 8, 9, 10, 11)
MASKS = tuple(i for i in range(256) if i.bit_count() == 4)
RL = (0, 9, 14, 23, 27, 28, 41, 42, 46, 55, 60, 69)
NC = 29400
NE = factorial(12) // 2


def rank_edge(p):
    slots.require(sorted(p) == list(range(12)) and not slots.parity(p), 'illegal edge permutation')
    free = list(range(12))
    rank = 0
    for value in p[:10]:
        rank = rank * len(free) + free.index(value)
        free.remove(value)
    return rank


def unrank_edge(e):
    slots.require(0 <= e < NE, 'edge range')
    free = list(range(12))
    p = []
    for n in range(11, 1, -1):
        digit, e = divmod(e, factorial(n) // 2)
        p.append(free.pop(digit))
    p.extend(free)
    if slots.parity(p):
        p[-1], p[-2] = p[-2], p[-1]
    return tuple(p)


def center_masks(c):
    slots.require(0 <= c < NC, 'centre range')
    pair, r = divmod(c // 2, 12)
    u, f = divmod(pair, 35)
    return MASKS[u], MASKS[f], MASKS[RL[r]]


def center_rank(u, f, r, bit):
    ru, rf = u >> 7, f >> 7
    a = MASKS.index(u ^ (255 * ru))
    b = MASKS.index(f ^ (255 * rf))
    t = RL.index(MASKS.index(r ^ (255 * (ru ^ rf))))
    return ((a * 35 + b) * 12 + t) * 2 + bit


def entry_tables():
    """Verify every generator's action on entire blocks, all centre codes, and wing parity."""
    masks = set(slots.TARGET_C)
    valid = []
    for m in range(36):
        cp, wp = slots.CP[m], slots.WP[m]
        preserves = (all(i // 8 == j // 8 for i, j in enumerate(cp)) and
                     {slots.norm(slots.CW[m](x), slots.RL) for x in masks} == masks and
                     {wp[i] for i in range(12)} == set(range(12)) and not slots.parity(wp))
        if preserves:
            valid.append(m)
    slots.require(tuple(valid) == geom.S3, 'fixed-frame entry stabilizers')
    return valid


def move_tables():
    apull, bpush, centers = [], [], []
    for m in entry_tables():
        a, b = (tuple(FEM.index(slots.WP[m][i+h]-h) for i in FEM) for h in (0, 12))
        apull.append(tuple(a.index(i) for i in range(12)))
        bpush.append(b)
        flips = slots.parity(b) ^ (m % 3 != 1)
        cp = slots.CP[m]
        images = [[slots.perm_mask(x, [cp[8*j+i] % 8 for i in range(8)]) for x in range(256)]
                  for j in range(3)]
        row = []
        for c in range(0, NC, 2):
            u,f,r = (images[j][mask] for j,mask in enumerate(center_masks(c)))
            new = center_rank(u, f, r, flips)
            row.extend((new, new ^ 1))
        centers.append(row)
    return apull, bpush, centers


def transition(e, c, m, tables):
    a,b,ct = tables
    p = unrank_edge(e)
    return rank_edge([b[m][p[i]] for i in a[m]]), ct[m][c]


def write_tables(path):
    from array import array
    import sys
    a,b,ct = move_tables()
    with path.open('wb') as f:
        for m in range(len(a)):
            f.write(bytes(a[m]) + bytes(b[m]))
            row = array('H', ct[m]); slots.require(row.itemsize == 2, 'uint16 size')
            if sys.byteorder != 'little': row.byteswap()
            row.tofile(f)


def physical_predecessor(solution, final_quarter):
    """x = y m^-1; y is a reachable labelled lift, from the inverse of a reducing word."""
    y = geom.act(geom.I, geom.inverse(solution))
    return geom.act(y, geom.inverse((final_quarter,)))


def quarter_landing(e, c, m):
    """One R or L quarter turn on the raw coordinate when the landing remains in E3.

    Canonical labels for calculating the slot action only. Successful words are
    separately replayed on legal 96-sticker lifts built from a stage-3 anchor.
    """
    slots.require(m in (3,5,12,14), 'R/L quarters only')
    relative = unrank_edge(e)
    wings = [0]*24
    for i, slot in enumerate(FEM):
        wings[slot] = FEM[relative[i]]
        wings[slot+12] = FEM[i]+12
    masks = center_masks(c)
    colors = [axis+3*(1-(masks[block]>>i & 1))
              for block,axis in enumerate((0,2,1)) for i in range(8)]
    cp = (c&1) ^ 1 ^ slots.parity(FEM)
    slots.require(geom.stage3_parts(wings,colors,cp)==(e,c),'canonical lift')
    def push(values, perm):
        result=[0]*24
        for i, target in enumerate(perm): result[target]=values[i]
        return result
    return geom.stage3_parts(push(wings,slots.WP[m]),push(colors,slots.CP[m]),cp^1)
