"""Classify all universal returns of the form Uw2 u V, for any outer word u
and one last wide turn V. Physical solved colours are kept separate from
virtual facelet symbols. The BFS ranges over conjugates of the inner slice.
"""
import argparse
from collections import Counter
from itertools import product
import subprocess

from research import interface as q
from research.phase2 import CENTERS, WINGS, move_perm, parity
from run import BUILD, ROOT, binary, read_json, write_json

INNER = q.parse('U2 Uw2')

def supports(slots):
    e=q.act(q.I,INNER)
    first={s:next(i for i,(xyz,_) in enumerate(q.STICKERS) if xyz==s) for s in slots}
    p=[slots.index(q.STICKERS[e[first[s]]][0]) for s in slots]
    q.require(all(p[p[i]]==i for i in range(24)),'slice is not an involution')
    return tuple((i,j) for i,j in enumerate(p) if i<j)

def component(slots):
    start=supports(slots);states=[start];ids={start:0};rows=[]
    perms=[move_perm(slots,m) for m in range(18)]
    for pairs in states:
        row=[]
        for p in perms:
            next_pairs=tuple(sorted(tuple(sorted((p[a],p[b]))) for a,b in pairs))
            if next_pairs not in ids:ids[next_pairs]=len(states);states.append(next_pairs)
            row.append(ids[next_pairs])
        rows.append(row)
    return states,rows

def candidate_components(states,slots,wide):
    p=move_perm(slots,wide)
    labels=[i//4 if slots==CENTERS else i%12 for i in range(24)]
    for j,pairs in enumerate(states):
        after=labels.copy()
        for a,b in pairs:after[a],after[b]=after[b],after[a]
        moved=[None]*24
        for i,v in enumerate(after):moved[p[i]]=v
        if slots==CENTERS:
            good=all(len(set(moved[i:i+4]))==1 for i in range(0,24,4))
        else: good=moved[:12]==moved[12:]
        if good:yield j

def product_search(ct,wt,keys):
    data=[f'{len(ct)} {len(wt)}',*(' '.join(map(str,r)) for r in ct+wt),str(len(keys)),*map(str,keys)]
    p=subprocess.run([binary('slice_orbit')],input='\n'.join(data),text=True,capture_output=True,check=True)
    paths={};layers=[]
    for line in p.stdout.splitlines():
        tag,k,*rest=line.split();k=int(k);v=list(map(int,rest))
        if tag=='L':
            q.require(k==len(layers) and len(v)==1,'missing level');layers.append(v[0]);continue
        q.require(tag=='P' and k not in paths,'invalid probe');paths[k]=None if v==[-1] else tuple(v)
    q.require(set(paths)==set(keys),'missing product probes')
    return layers,paths

# Outer representatives for all parity-compatible effects, in the fixed centre frame.
EFFECT_WORDS = ('U2','D2',"U R2 L2 U D' F2 B2 D","U R2 L2 U' D F2 B2 D")

def cubie_parities(h):
    blocks={}
    for i,(v,_) in enumerate(q.KEYLIST):blocks.setdefault(v,[]).append(i)
    answer=[]
    for n in (2,3):
        positions=[v for v,slots in blocks.items() if len(slots)==n]; perm=[]
        for v in positions:
            homes={q.KEYLIST[h[i]][0] for i in blocks[v]}
            q.require(len(homes)==1,'torn virtual cubie')
            perm.append(positions.index(homes.pop()))
        q.require(len(set(perm))==len(perm),'duplicated virtual cubie');answer.append(parity(perm))
    return answer

def classify():
    cs,ct=component(CENTERS);ws,wt=component(WINGS);targets={}
    for wide in range(18,36):
        centers=list(candidate_components(cs,CENTERS,wide));wings=list(candidate_components(ws,WINGS,wide))
        for c,w in product(centers,wings):targets.setdefault(c*len(ws)+w,[]).append(wide)
    levels,paths=product_search(ct,wt,sorted(targets));rows=[]
    effects={};pairs=0
    outers={q.normalize(q.act(q.SYMBOLS,q.parse(word))):word for word in EFFECT_WORDS}
    for key in sorted(paths):
        u=paths[key]
        if u is None:continue
        c=w=0
        for m in u:c=ct[c][m];w=wt[w][m]
        q.require(c*len(ws)+w==key,'orbit witness')
        iu=q.inverse(u)
        for wide in targets[key]:
            pairs+=1
            # This is e_u V, following the outer word U2 u.
            full=iu+INNER+u+(wide,)
            x=q.act(q.SYMBOLS,full);h=q.normalize(x)
            if h is None:continue
            effect=bytes(h);effects[effect]=effects.get(effect,0)+1
            r=next(i for i,f in enumerate(q.FRAMES) if q.apply(x,f)==bytes(h[j] for j in q.SYMBOLS))
            edge,corner=cubie_parities(h)
            q.require((edge==corner)==(effect in outers),'unclassified reduced action')
            rows.append({'legal_outer_effect':outers.get(effect),'edge_parity':edge,'corner_parity':corner,'center_support':cs[c],'wing_support':ws[w],'setup':q.spell(u),'closing':q.MOVES[wide],
                         'effect':list(h),'frame':r})
    return {'center_orbit':len(cs),'wing_orbit':len(ws),'product_bfs_layers':levels,'reachable_conjugates':sum(levels),
            'distinct_product_candidates':len(paths),'reachable_product_candidates':sum(v is not None for v in paths.values()),
            'candidate_closings_on_reachable_states':pairs,'symbolic_returns':len(rows),'different_reduced_effects':len(effects),
            'legal_closings':sum(r['legal_outer_effect'] is not None for r in rows),'legal_effects':len(outers),
            'legal_fraction_of_conjugates':[len({(r['center_support'],r['wing_support']) for r in rows if r['legal_outer_effect']}),sum(levels)],
            'returns_by_closing':dict(Counter(r['closing'] for r in rows)), 'returns':rows}

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--write-reference',action='store_true');a=p.parse_args()
    r=classify();write_json((ROOT/'results' if a.write_reference else BUILD)/'slice_orbit.json',r)
    if not a.write_reference:
        import json
        q.require(json.loads(json.dumps(r))==read_json(ROOT/'results'/'slice_orbit.json'),'reference mismatch')
    print({k:v for k,v in r.items() if k!='returns'})
