"""Count the actual union of certified families, before/after proper rotations."""
import csv
import json
import math
from collections import defaultdict
from pathlib import Path

from research.phase2 import CP, WP, SPLITS, lookup, norm, parity, require

ROOT=Path(__file__).resolve().parent


def turns():
    # y = Uw Dw' and x = Rw Lw'. Both are free whole-cube rotations. Generate
    # their actions on centers AND wings to check signs and group size.
    ident=tuple(range(24)); start=(ident,ident)
    def compose(a,b): return tuple(b[i] for i in a)
    gen=[(compose(CP[u],CP[v]),compose(WP[u],WP[v])) for u,v in ((18,29),(21,32))]
    seen={start}; todo=[start]
    while todo:
        c,w=todo.pop()
        for g,h in gen:
            pair=(compose(c,g),compose(w,h))
            if pair not in seen: seen.add(pair); todo.append(pair)
    require(len(seen)==24 and all(parity(w)==0 for _,w in seen),'not the proper cube group')
    return [lookup(c) for c,_ in sorted(seen)]


def collect(manifest, maps):
    restrictions=defaultdict(lambda:[0,0,0])
    for r in manifest:
        require(r['coverage']['all_matchings_certified'], 'uncertified family')
        i=r['distinguished_axis']; base=r['axes']; color=r['four_center_halves'][i]
        for fn in maps:
            t=tuple(sorted(map(fn,base))); a=fn(base[i]); c=norm(fn(color),a)
            local=sum(1<<j for j,s in enumerate(k for k in range(24) if a>>k&1) if c>>s&1)
            restrictions[t+(r['initial_wing_parity'],)][t.index(a)] |= 1<<SPLITS.index(local)
    return restrictions


def measure(restrictions,rows):
    whole=sum(35**3-math.prod(35-s.bit_count() for s in slots) for slots in restrictions.values())
    tail=0; total=0; best=None; best_gain=0; biggest=0
    for row,(k,bad) in enumerate(rows):
        cert=restrictions.get(k,(0,0,0))
        left=[s & ~t for s,t in zip(bad,cert)]
        n=math.prod(x.bit_count() for x in bad); remain=math.prod(x.bit_count() for x in left)
        total+=n; tail+=n-remain; biggest=max(biggest,n)
        if remain:
            for axis,v in enumerate(left):
                gain=remain//v.bit_count()
                if gain>best_gain:
                    best_gain=gain
                    best={'row':row,'axis':axis,'rank':(v&-v).bit_length()-1,'raw_joint_cases_if_certified':gain}
    require(total==268528, 'incomplete joint-tail catalog')
    return {'distinct_partition_parity_keys':len(restrictions),'distinct_split_triples':whole,
            'joint12_certified':tail,'joint12_total':total,'joint12_remaining':total-tail,
            'largest_joint_fiber':biggest,'next_candidate_without_symmetry_bonus':best}


def summary(manifest,table):
    rows=[]
    with table.open(encoding='ascii',newline='') as f:
        for r in csv.DictReader(f,delimiter='\t'):
            k=tuple(int(r[s]) for s in ('A','B','D','parity'))
            rows.append((k,[int(r['splits_'+s]) for s in ('A','B','D')]))
    return {'without_spatial_lift':measure(collect(manifest,[lambda x:x]),rows),
            'with_24_proper_rotations':measure(collect(manifest,turns()),rows)}


if __name__=='__main__':
    m=json.loads((ROOT/'results'/'families.json').read_text(encoding='ascii'))
    s=summary(m,ROOT/'build'/'axes'/'joint12.tsv')
    print(json.dumps(s,indent=2))
