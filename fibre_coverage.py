"""Audit and reproduce complete Kociemba-subgroup fibres at the Uw2 boundary.

--rebuild re-enumerates every bit in the listed fibres. The default checks
individual paths, coset keys, complements' authenticated inventories and
all reported arithmetic offline. Logs alone do not certify an external BFS.
"""
from __future__ import annotations

import argparse
import hashlib
import gzip

from boundary import inverse_perm
from boundary_fibres import (CACHE, ORDER, catalogue, direct_block, enumerate_bits,
                             oracle_check, prepare, subgroup_masks)
from hard_depth20 import symmetries
from research import interface as q
from research.singmaster import facelets, listing
from run import ROOT, read_json, write_json

CERT=ROOT/'certificates'/'boundary_fibres.json'
REPORT=ROOT/'results'/'boundary_fibres.json'
TOTAL=43252003274489856000

def digest(lines):
    h=hashlib.sha256()
    for s in sorted(lines):h.update((s+'\n').encode('ascii'))
    return h.hexdigest()

def outer(w):return q.normalize(q.act(q.SYMBOLS,w))

def orbit_keys(word):
    # H is fixed by symmetries preserving the vertical axis. On the physical
    # boundary Dw2 followed by a free rigid half turn is precisely Uw2.
    mask=subgroup_masks();perms=symmetries();keys=set()
    q.require(any(q.apply(q.P[28],s)==q.P[q.WIDE2] for s in q.FRAMES),'opposite wide half-turn')
    for mp in perms:
        if mp[q.WIDE2] not in (q.WIDE2,28):continue
        q.require({mp[m] for m in (0,1,2,4,7,9,10,11,13,16)}=={0,1,2,4,7,9,10,11,13,16},'incompatible fibre symmetry')
        keys.add(q.apply(mask,outer(tuple(mp[m] for m in word))))
    return keys

def complete_shallow_layers(covered,depth):
    mask=subgroup_masks();turns=[outer((m,)) for m in range(18)]
    frontier={mask};seen=set();sizes=[]
    for _ in range(depth+1):
        q.require(frontier<=covered,'uncovered coordinate in shallow quotient layer')
        sizes.append(len(frontier));seen.update(frontier)
        frontier={q.apply(k,p) for k in frontier for p in turns}-seen
    return sizes

def verify(cert,*,rebuild=False,threads=12):
    q.require(TOTAL%ORDER==0,'subgroup index'); mask=subgroup_masks()
    goals={q.apply(q.FACE,f) for f in q.FRAMES}; allkeys=set(); covered={18:set(),19:set(),20:set()}
    result={};exe=prepare() if rebuild else None
    if rebuild:q.require(oracle_check(exe)==(22,12),'full-set orientation test')
    for row in cert['blocks']:
        name=row['representative'];a=q.parse(name);key=q.apply(mask,outer(a));keys=orbit_keys(a)
        q.require(keys.isdisjoint(allkeys),'overlapping blocks');allkeys.update(keys)
        cap=row['budget'];base=row['bitmap_core'];missing=ORDER-base
        q.require(cap in (18,19,20) and 0<=base<=ORDER,'bitmap count');raw=row['complement_sha256']
        tag=row['tag']; dump=CACHE/(tag+'-audit.sing');entries=row['witnesses'];holes=set()
        for w in entries:
            s=w['z'];u=q.parse(w['outer_setup']);v=q.parse(w['solution'])
            q.require(all(m<18 for m in u) and len(v)<=cap and s not in holes,'duplicate or bad solution cost')
            z=facelets(s);q.require(outer(u)==z and listing(z)==s and q.apply(mask,z)==key,'wrong cubie word or wrong coset')
            q.require(q.act(q.FACE,u+(q.WIDE2,)+v) in goals,'failed physical boundary word');holes.add(s)
        # Small complements are stored in full, including unfilled entries.
        if 'remaining_archive' in row:
            q.require(row['remaining_archive']=='superflip_open.sing.gz' and 'remaining' not in row,'unexpected complement file')
            outstanding=gzip.decompress((CERT.parent/row['remaining_archive']).read_bytes()).decode('ascii').splitlines()
        else:outstanding=row.get('remaining',[])
        q.require(len(holes)+len(outstanding)<=missing and holes.isdisjoint(outstanding),'complement overlap')
        if row.get('complete_inventory',False):
            q.require(len(set(outstanding))==len(outstanding) and len(holes)+len(outstanding)==missing and
                      digest(holes|set(outstanding))==raw,'wrong complete complement')
            q.require(all(q.apply(mask,facelets(s))==key for s in outstanding),'wrong coset in complement')
        else:q.require(not entries and not outstanding,'positive claims require audited complement membership')
        if rebuild:
            if row['method']=='direct':
                n=direct_block(a,row['direct_depth'],cap-1,threads,tag,dump)
            else:
                seeds=[((q.WIDE2,),(),row['direct_depth'])]+[(v,t,row['cheap_depth'] if len(v)==4 or len(t)==8
                      else row['macro_depth']) for v,t in catalogue()]
                layers=enumerate_bits(exe,a,seeds,cap,threads,tag,holes=dump);n=layers[-1][2]
            lines=dump.read_text('ascii').splitlines();q.require(n==base and len(lines)==len(set(lines))==missing and
                         digest(lines)==raw and holes.issubset(lines),'regenerated complement differs')
        n=base+len(holes);q.require(n<=ORDER,'overcount')
        result[name]={'budget':cap,'base_covered':base,'extra_paths':len(holes),'open_in_representative':ORDER-n,
                      'orbit_cosets':len(keys),'uniform':n==ORDER}
        for b in covered:
            if b>=cap and n==ORDER:covered[b].update(keys)
    counts={b:len(keys) for b,keys in covered.items()}
    shallow=complete_shallow_layers(covered[19],2)
    return {'metric':'OBTM','completely_covered_quotient_layers_at_19':shallow,'subgroup_order':ORDER,'total_right_cosets':TOTAL//ORDER,
            'representatives':result,'complete_distinct_blocks_by_boundary_budget':counts,
            'states_in_complete_blocks':{b:n*ORDER for b,n in counts.items()},'global_52':'OPEN','global_51':'OPEN'}

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--rebuild',action='store_true');p.add_argument('--threads',type=int,default=12);args=p.parse_args()
    r=verify(read_json(CERT),rebuild=args.rebuild,threads=args.threads)
    import json
    q.require(json.loads(json.dumps(r))==read_json(REPORT),'report mismatch');print(r)
