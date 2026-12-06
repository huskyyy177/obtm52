"""Exact short phase-2 search and matching certificates, in the TPR finish frame.

Only Python's standard library. Masks are old-position -> new-position transfers.
Layer counts for the normalized 23-move alphabet are checked against r54.
"""
from __future__ import annotations

import collections
import itertools
import math
import random

FULL = (1 << 24) - 1
RL = 0xff0000
OTHER = FULL ^ RL
UD = 0xff
H0 = (1 << 12) - 1
CODES = (0, 18, 28, 46, 54, 56)
SPLITS = tuple(m for m in range(128) if m.bit_count() == 4)
TARGET_C = {SPLITS[k // 2] << 16: k for k in CODES}
FACES = ('U', 'R', 'F', 'D', 'L', 'B')
FAMILIES = FACES + tuple(f + 'w' for f in FACES)
MOVES = tuple(f + suffix for f in FAMILIES for suffix in ('', '2', "'"))
P2 = tuple(range(18)) + (19, 21, 22, 23, 25)

# First corner in each clockwise 2x2 face ring, in U,D,F,B,R,L order.
SEEDS = ((-1,3,-1), (-1,-3,1), (-1,1,3), (1,1,-3), (3,1,1), (-3,1,-1))
# The partner wing of each position 0..11 is 12 positions later.
WING_HALF = ((-1,3,3),(-3,3,-1),(1,3,-3),(3,3,1),(-1,-3,-3),(-3,-3,1),
             (1,-3,3),(3,-3,-1),(-3,-1,3),(-3,1,-3),(3,-1,-3),(3,1,3))
WINGS = WING_HALF + tuple(tuple(-v if abs(v)==1 else v for v in x) for x in WING_HALF)
AXIS = (1, 0, 2, 1, 0, 2)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def quarter(point, axis, sign):
    i, j = (axis+1) % 3, (axis+2) % 3
    v = list(point)
    v[i], v[j] = sign*v[j], -sign*v[i]
    return tuple(v)


def rotations(point, axis, sign):
    for _ in range(4):
        yield point
        point = quarter(point, axis, sign)


CENTERS = tuple(v for seed, face in zip(SEEDS, (0,3,2,5,1,4))
                for v in rotations(seed, AXIS[face], 1 if face < 3 else -1))


def move_perm(positions, move):
    face = move // 3 % 6
    axis, sign = AXIS[face], (1 if face < 3 else -1)
    dest = []
    for point in positions:
        if sign*point[axis] >= (1 if move >= 18 else 3):
            for _ in range(1 + move % 3):
                point = quarter(point, axis, sign)
        dest.append(positions.index(point))
    return tuple(dest)


def perm_mask(x, perm):
    out = 0
    while x:
        bit = x & -x
        out |= 1 << perm[bit.bit_length()-1]
        x ^= bit
    return out


def parity(perm):
    return sum(a > b for a,b in itertools.combinations(perm,2)) % 2


def norm(x, container=FULL):
    return min(x, container ^ x)


def lookup(perm):
    rows = tuple(tuple(perm_mask(x<<s, perm) for x in range(256)) for s in (0,8,16))
    def apply(x):
        return rows[0][x&255] | rows[1][x>>8&255] | rows[2][x>>16]
    return apply


CP = tuple(move_perm(CENTERS,m) for m in range(36))
WP = tuple(move_perm(WINGS,m) for m in range(36))
CW = tuple(map(lookup,CP))
EW = tuple(map(lookup,WP))
TOGGLE = tuple(map(parity,WP))


def good_masks(depth):
    """All (center code, cut) pairs admitting <=depth moves, not sampled words."""
    require(0 <= depth <= 5, 'supported depth is 0..5')
    frontier = {(UD,c,0,H0) for c in TARGET_C}
    seen = set(frontier)
    sizes = [len(frontier)]
    goods = {code:set() for code in CODES}
    for d in range(depth+1):
        for b,c,p,h in frontier:
            if b==UD and not p and c in TARGET_C:
                goods[TARGET_C[c]].add(h)
        if d == depth:
            break
        fresh = set()
        for b,c,p,h in frontier:
            for m in P2:
                state = (norm(CW[m](b),OTHER), norm(CW[m](c),RL), p ^ TOGGLE[m], norm(EW[m](h)))
                if state not in seen:
                    fresh.add(state)
        frontier = fresh
        seen.update(fresh)
        sizes.append(len(fresh))
    require(sizes == [6,18,270,3654,45646,632858][:depth+1], 'phase-2 reference layers disagree')
    return goods, sizes


def legal_cuts(pairs, wing_sign=0):
    """One H per complement pair; f required by the physical wing permutation."""
    pairs = sorted((min(a,b),max(a,b)) for a,b in pairs)
    require(sorted(v for ab in pairs for v in ab) == list(range(24)), 'not a perfect matching')
    small, large = zip(*pairs)
    q = parity(small + large)
    # Fix the last pair on its smaller endpoint to remove complementation.
    for t in range(1 << 11):
        if (q ^ (t.bit_count() & 1)) == wing_sign:
            yield norm(sum(1 << ab[t>>i & 1] for i,ab in enumerate(pairs)))


def witness_report(goods, sizes):
    # Rejection sampling merely proposes a matching. Its negative certificate
    # consists of checking ALL 1,024 legal cuts, for each of the six codes.
    rng = random.Random(44)
    cells = list(range(24))
    union = set.union(*goods.values())
    for _ in range(10_000):
        rng.shuffle(cells)
        pairs = sorted(sorted(cells[i:i+2]) for i in range(0,24,2))
        cuts = set(legal_cuts(pairs))
        require(len(cuts)==1024, 'wrong legal cut count')
        if cuts.isdisjoint(union):
            break
    else:
        raise RuntimeError('did not find a witness in the proposal budget')
    # Each balanced H is crossed by 12! matchings, exactly half at the
    # prescribed sign (swap the mates of two endpoints on one side).
    matchings = math.prod(range(1,24,2))
    per_mask = math.factorial(12)//2
    return {'metric':'OBTM', 'normalized_phase2_moves':[MOVES[m] for m in P2],
            'bfs_layers':sizes, 'good_masks_per_code':{str(k):len(v) for k,v in goods.items()},
            'good_masks_union':len(union), 'all_matchings':matchings,
            'matchings_per_legal_mask':per_mask, 'masks_necessary_for_all_matchings':
            (matchings+per_mask-1)//per_mask, 'missed_matching':pairs,
            'physical_wing_parity_at_endpoint':0, 'legal_cuts_checked':len(cuts),
            'legal_hits_per_code':{str(k):len(cuts&v) for k,v in goods.items()}}
