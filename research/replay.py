"""Bind every phase-1 word to its physical 24-wing transfer, without dense IDs."""
from __future__ import annotations

import csv
import itertools
from pathlib import Path

from .phase2 import (CW, FULL, OTHER, RL, SPLITS, TARGET_C, TOGGLE, UD, WP,
                     norm, parity, require)


def deposit(bits, container):
    value = 0
    while bits:
        if bits & 1:
            value |= container & -container
        bits >>= 1
        container &= container - 1
    return value


def case_from_row(path: Path, index=0, axis=None, rank=None):
    require(index>=0, 'negative fiber index')
    with path.open(encoding='ascii', newline='') as f:
        row = next(itertools.islice(csv.DictReader(f, delimiter='\t'), index, None), None)
    require(row is not None, 'missing fiber')
    masks = tuple(int(row[n]) for n in ('A','B','D'))
    require((masks[0]|masks[1]|masks[2])==FULL and all(m.bit_count()==8 for m in masks), 'bad partition')
    bad = [int(row['splits_'+n]) for n in ('A','B','D')]
    require(all(0<s<1<<35 for s in bad), 'invalid split set')
    ranks = [(s & -s).bit_length()-1 for s in bad]
    if axis is not None:
        require(axis in range(3) and rank in range(35) and (1<<rank)&bad[axis], 'not a hard split')
        ranks[axis] = rank
    halves = tuple(deposit(SPLITS[r], a) for r,a in zip(ranks,masks))
    p = int(row['parity'])
    require(p in (0,1), 'invalid physical wing parity')
    return masks, halves, p


def word_transfer(case, axis, word):
    masks, halves, p = case
    require(axis in range(3) and len(word)==12 and all(m in range(36) for m in word), 'bad word')
    a,b,c = masks[axis],masks[(axis+1)%3],halves[axis]
    transfer = tuple(range(24))
    for m in word:
        a,b,c = CW[m](a), CW[m](b), CW[m](c)
        p ^= TOGGLE[m]
        transfer = tuple(WP[m][j] for j in transfer)
    # These pairs of opposite wide turns are WHOLE rotations, not paid moves.
    frame = {0xff:(24,35), 0xff00:(18,29), RL:()}.get(a)
    require(frame is not None, 'word misses the axis target')
    for m in frame:
        a,b,c = CW[m](a), CW[m](b), CW[m](c)
        p ^= TOGGLE[m]
        transfer = tuple(WP[m][j] for j in transfer)
    require(a==RL and norm(b,OTHER)==UD and norm(c,RL) in TARGET_C and p==0,
            'word misses the enhanced target after frame normalization')
    require(parity(transfer)==case[2], 'transfer sign does not match the initial wings')
    return TARGET_C[norm(c,RL)], transfer


def prepare(case, words_path: Path, directory: Path, goods, axes=(0,1,2)):
    directory.mkdir(parents=True, exist_ok=True)
    sigs = set()
    counts = [0,0,0]
    with words_path.open(encoding='ascii', newline='') as f:
        r = csv.reader(f, delimiter='\t')
        require(next(r)==['axis']+['m'+str(i) for i in range(1,13)], 'bad words header')
        for line in r:
            axis,*word = map(int,line)
            require(axis in range(3), 'bad axis')
            if axis not in axes:
                continue
            sigs.add(word_transfer(case,axis,word))
            counts[axis] += 1
    require(axes and all(counts[i] for i in axes), 'missing distinguished axis')
    with (directory/'transfers.tsv').open('w', encoding='ascii', newline='\n') as f:
        for code,perm in sorted(sigs):
            print(code,*perm,sep='\t',file=f)
    with (directory/'good4.tsv').open('w', encoding='ascii', newline='\n') as f:
        for code,ms in sorted(goods.items()):
            for h in sorted(ms):
                print(code,h,sep='\t',file=f)
    return {'axes':list(case[0]), 'four_center_halves':list(case[1]),
            'initial_wing_parity':case[2], 'words_per_axis':counts,
            'distinct_code_transfer_pairs':len(sigs)}
