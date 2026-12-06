"""Reproduce same-entry reduction covers and the classification of short suffixes.

--rebuild recomputes all bits for each certified block. --regenerate-routes
re-runs the equal-length search over the 23 published stage-3 entries. The
ordinary mode checks the finite shallow search and every stored positive path.
"""
from __future__ import annotations

import argparse
import gzip
from collections import Counter, defaultdict
from itertools import product
import subprocess

from boundary import inverse_perm
from boundary_fibres import CACHE, ORDER, direct_block, prepare, run_bitmap, subgroup_masks, write_sources
from fibre_coverage import digest, outer
from research.singmaster import listing
from junction import rotation_words, search_program
from research import interface as q, junction as j
from research.singmaster import facelets
from run import BUILD, ROOT, read_json

CERT = ROOT/'certificates'/'joint_routes.json'
SURVEY = ROOT/'results'/'joint_route_survey.json'
SUFFIXES = ROOT/'results'/'joint_suffixes.json'
SHALLOW_WORDS = ROOT/'certificates'/'joint_suffix_effects.json'
SHELL_TRANSPORT = ROOT/'certificates'/'joint_shell_transport.json'
FAMILY = ROOT/'certificates'/'joint_entry_blocks.json'
FAMILY_REPORT = ROOT/'results'/'joint_entry_blocks.json'
REPORT = ROOT/'results'/'joint_routes.json'
SOURCE = ROOT/'data'/'global_source.json'


def suffix_classes():
    """Raw spheres in the fixed stage coordinate, then proper rotation orbits."""
    tables = j.move_tables()
    frontier = {(0,0): ()}
    visited = set(frontier)
    rotations = []
    lookup = {v:i for i,v in enumerate(q.P)}
    for frame in q.FRAMES:
        inv = inverse_perm(frame)
        mp = tuple(lookup[q.apply(q.apply(inv,p),frame)] for p in q.P)
        if {mp[m] for m in q.S3} == set(q.S3): rotations.append(mp)
    q.require(len(rotations)==8,'proper stage stabilizer')
    levels = []
    for depth in range(1,4):
        layer = {}
        for (e,c),path in frontier.items():
            for m,physical in enumerate(q.S3):
                dest = j.transition(e,c,m,tables)
                if dest not in visited: layer.setdefault(dest,path+(physical,))
        visited.update(layer)
        frontier = layer
        unseen = set(frontier)
        orbits = []
        while unseen:
            key = min(unseen)
            path = frontier[key]
            orbit = {q.stage3_coord(q.act(q.I,tuple(mp[m] for m in path))) for mp in rotations}
            q.require(key in orbit and orbit<=unseen,'suffix orbit')
            unseen.difference_update(orbit)
            orbits.append({'coord':list(key),'outward':q.spell(path),'size':len(orbit)})
        levels.append({'depth':depth,'raw':len(frontier),'proper_rotation_orbits':orbits})
    return levels


def partition(symbols):
    labels = {key:i for i,key in enumerate(dict.fromkeys(symbols))}
    return bytes(map(labels.__getitem__,symbols))


def transport_shells(certify=False):
    """Transport complete fibres between physical suffixes, even when the
    spatial conjugation changes the distinguished axis of the stage alphabet.
    A coincidence of sticker partitions is only a filter. Accept an equality
    after identifying a proper frame and verifying an actual outer turn word.
    """
    levels=suffix_classes()
    mirror=bytes(q.INDEX[((-x,y,z),(-a,b,c))] for (x,y,z),(a,b,c) in q.STICKERS)
    spatial=(*q.FRAMES,*(q.apply(r,mirror) for r in q.FRAMES))
    lookup={p:m for m,p in enumerate(q.P)}
    maps=[tuple(lookup[q.apply(q.apply(inverse_perm(r),p),r)] for p in q.P) for r in spatial]
    proper={w:r for r,w in rotation_words().items()}
    saved={} if certify else {(r['depth'],tuple(r['coord'])):r for r in read_json(SHELL_TRANSPORT)}
    output=[]; summary=[]; effects={bytes(range(54)):()}
    for level in levels:
        reps=[]; sizes=Counter(); depth=level['depth']
        for item in level['proper_rotation_orbits']:
            key=tuple(item['coord']); w=q.parse(item['outward']); start=q.act(q.SYMBOLS,w)
            if certify:
                row=None
                for n,(test,_) in enumerate(reps):
                    for g,mp in enumerate(maps):
                        v=tuple(mp[m] for m in test)
                        x=q.act(start,q.inverse(v)); t=q.normalize(x)
                        if t is None: continue
                        if t not in effects:
                            from fibre_witnesses import two_phase
                            proposed,=two_phase([listing(t)],22,100,1)
                            if outer(proposed)!=t: continue
                            effects[t]=proposed
                        f=next(r for r in q.FRAMES if q.apply(x,r)==q.act(q.SYMBOLS,effects[t]))
                        row={'depth':depth,'coord':list(key),'representative':n,'symmetry':g,
                             'outer':q.spell(effects[t]),'frame':list(rotation_words()[f])}
                        break
                    if row is not None: break
                if row is None:
                    row={'depth':depth,'coord':list(key),'representative':len(reps),'symmetry':0,'outer':'','frame':[]}
            else: row=saved[(depth,key)]
            n=row['representative']; g=row['symmetry']; t=q.parse(row['outer']); f=proper.get(tuple(row['frame']))
            q.require(0<=n<=len(reps) and 0<=g<48 and f is not None and all(m<18 for m in t),'suffix transport fields')
            if n==len(reps): reps.append((w,key))
            v=tuple(maps[g][m] for m in reps[n][0]); x=q.act(start,q.inverse(v))
            q.require(q.apply(x,f)==q.act(q.SYMBOLS,t),'invalid physical shell transport')
            sizes[n]+=item['size']; output.append(row)
        summary.append({'depth':depth,'raw':level['raw'],'templates':[
            {'outward':q.spell(w),'coord':list(key),'raw_classes_assigned':sizes[n]} for n,(w,key) in enumerate(reps)]})
    if certify:
        from run import write_json
        write_json(SHELL_TRANSPORT,output)
    else: q.require(len(saved)==len(output),'unexpected shell entries')
    return summary


def shallow_routes(propose=False):
    """All physical words through three moves, including repeated faces.

    Injective relabeling and whole-cube reorientation of a solved symbolic
    cube preserve its slot equality partition. Bucket on this necessary
    condition only. Replay every surviving word on all physical stickers.
    """
    catalogue = {} if propose else {tuple(r['coord']):r for r in read_json(SHALLOW_WORDS)}
    generated = []
    levels = suffix_classes()
    public = read_json(SOURCE)['sample_routes']
    ends = [(row, q.act(q.SYMBOLS,q.inverse(q.parse(row['word'])[-3:]))) for row in public]
    bags = defaultdict(list)
    count = 0
    for k in range(4):
        for w in product(range(36),repeat=k):
            pattern = q.act(q.SYMBOLS,q.inverse(w))
            bags[partition(pattern)].append(w)
            count += 1
    q.require(count==47989,'shallow word count')
    for level in levels:
        k = level['depth']
        hist = Counter()
        for item in level['proper_rotation_orbits']:
            start = q.act(q.SYMBOLS,q.parse(item['outward']))
            effects = {}
            witnesses = {}
            for w in bags[partition(start)]:
                if len(w)>k: continue
                t = q.normalize(q.act(start,w))
                # Also count collapsed effects of either 3x3 parity. A unique
                # identity in this superset rules out every legal alternative.
                if t is not None:
                    effects[t]=min(len(w),effects.get(t,k+1))
                    witnesses.setdefault(t,w)
            q.require(bytes(range(54)) in effects,'anchor no longer returns')
            item['shortest_unsplit']=min(effects.values())
            item['distinct_unsplit_effects']=len(effects)
            for t,w in witnesses.items():
                if t==bytes(range(54)): continue
                if propose:
                    from fibre_witnesses import two_phase
                    effect,=two_phase([listing(t)],22,150,1)
                    row={'coord':item['coord'],'alternative':q.spell(w),'outer':q.spell(effect)}
                    generated.append(row)
                else: row=catalogue[tuple(item['coord'])]
                effect=q.parse(row['outer']);w=q.parse(row['alternative'])
                q.require(len(w)<=k and all(m<18 for m in effect) and outer(effect)==t and
                          q.normalize(q.act(start,w))==t,'invalid shallow nontrivial effect')
            label = 'shorter' if min(effects.values())<k else 'rigid' if len(effects)==1 else 'multiple'
            item['classification']=label
            hist[label]+=item['size']
        level['raw_by_classification']=dict(sorted(hist.items()))
    public_counts = Counter()
    for row,start in ends:
        t = {q.normalize(q.act(start,w)) for w in bags[partition(start)]}
        t.discard(None)
        q.require(bytes(range(54)) in t,'published suffix anchor lost')
        public_counts[f"depth{row['source_depth']}_effects{len(t)}"] += 1
    if propose:
        from run import write_json
        write_json(SHALLOW_WORDS,generated)
    return {'all_obtm_words_through_three':count,'shells':levels,
            'published_last_three':dict(sorted(public_counts.items()))}


def lift_stage_orbits(propose=False):
    """Verify transport of every raw vertex, including stage-rotation twins.

    BFS chooses one word per vertex; it may differ from the rotated word used
    to generate the orbit. Compare those two physical fibres explicitly.
    """
    tables=j.move_tables(); levels=suffix_classes(); previous={(0,0):()}; seen=set(previous)
    lookup={p:i for i,p in enumerate(q.P)}; maps=[]
    for f in q.FRAMES:
        mp=tuple(lookup[q.apply(q.apply(inverse_perm(f),m),f)] for m in q.P)
        if {mp[m] for m in q.S3}==set(q.S3): maps.append(mp)
    identity=bytes(range(54));counts=[]
    for level in levels:
        layer={}
        for (e,c),w in previous.items():
            for i,m in enumerate(q.S3):
                k=j.transition(e,c,i,tables)
                if k not in seen: layer.setdefault(k,w+(m,))
        seen.update(layer); previous=layer; proved=set(); others=set()
        for rep in level['proper_rotation_orbits']:
            w=q.parse(rep['outward'])
            for mp in maps:
                v=tuple(mp[m] for m in w);k=q.stage3_coord(q.act(q.I,v));word=layer[k]
                effect=q.normalize(q.act(q.SYMBOLS,word+q.inverse(v)))
                if effect!=identity: others.add(effect)
                proved.add(k)
        q.require(proved==set(layer),'rotation images do not span raw shell')
        counts.append((len(proved),others))
    all_effects=set.union(*(v for _,v in counts))
    q.require(None not in all_effects,'raw orbit transport splits a pair')
    path=ROOT/'certificates/joint_shell_rotations.json'
    if propose:
        from fibre_witnesses import two_phase
        from run import write_json
        effects=sorted(all_effects)
        words=two_phase([listing(t) for t in effects],22,100,8)
        write_json(path,[q.spell(w) for w in words])
    words=[q.parse(v) for v in read_json(path)]
    q.require(all(all(m<18 for m in w) for w in words) and {outer(w) for w in words}==all_effects,
              'missing legal outer effect for a raw rotation lift')
    return [{'depth':i,'raw_coordinates':n,'extra_outer_effects':len(v)} for i,(n,v) in enumerate(counts,1)]


def read_routes(cert):
    src=next(r for r in read_json(SOURCE)['sample_routes'] if [r['e'],r['c']]==cert['coordinate'])
    anchor=q.parse(cert['anchor'])
    q.require(src['word']==cert['anchor'] and src['source_depth']==len(anchor),'published entry')
    initial=q.act(q.I,q.inverse(anchor))
    q.require(q.stage3_coord(initial)==tuple(cert['coordinate']),'anchor coordinate')
    base=q.act(q.SYMBOLS,q.inverse(anchor))
    frames={word:r for r,word in rotation_words().items()}
    routes=[]; effects=set()
    for row in cert['routes']:
        w=q.parse(row['word']); t=q.parse(row['outer']); r=frames.get(tuple(row['frame']))
        q.require(len(w)==len(anchor) and all(m in q.S3 for m in w) and
                  all(m<18 for m in t) and r is not None,'route cost or rotation')
        expected=q.act(q.SYMBOLS,t)
        q.require(q.apply(q.act(base,w),r)==expected,'route has wrong symbolic action')
        q.require(q.stage3_coord(q.act(initial,w))==(0,0),'route coordinate endpoint')
        effect=outer(t)
        q.require(effect not in effects,'duplicate outer effect'); effects.add(effect)
        routes.append((w,t,r,effect))
    q.require(any(w==anchor and not t for w,t,_,_ in routes),'anchor missing')
    return anchor,routes


def physical_tail(z,anchor,route,tail):
    w,_,r,_=route
    q.require(all(m<18 for m in tail),'non-outer tail')
    start=q.act(bytes(z[k] for k in q.SYMBOLS),q.inverse(anchor))
    return q.act(q.apply(q.act(start,w),r),tail)==q.SYMBOLS


def bitmap(exe,a,routes,limit,cap,threads,tag,holes=None,marked=None):
    sources=CACHE/(tag+'.sources')
    write_sources(sources,[(0,t,limit) for _,t,_,_ in routes])
    return run_bitmap(exe,a,sources,cap,threads,tag,holes=holes,marked=marked)


def small_oracle(exe,routes):
    """Three translated balls, enumerated independently in 54-facelet notation."""
    choices=routes[:3]
    # z*t = R is an explicit positive for the second, nontrivial route.
    a=(3,)+q.inverse(choices[1][1]); mask=subgroup_masks(); key=q.apply(mask,outer(a))
    inverses=[inverse_perm(t) for _,_,_,t in choices]
    ball=q.outer_ball(3)
    by_route=[]
    for ti in inverses:
        states={q.apply(u,ti) for u in ball}
        by_route.append({z for z in states if q.apply(mask,z)==key})
    truth=set.union(*by_route)
    q.require(truth and by_route[1],'empty direction test')
    dump=CACHE/'joint-small-oracle.sing'
    layers=bitmap(exe,a,choices,3,3,2,'joint-small-oracle',marked=dump)
    printed={facelets(s) for s in dump.read_text('ascii').splitlines()}
    q.require(printed==truth and layers[-1][2]==len(truth),'joint bitmap direction mismatch')
    return len(truth)


def audit(cert,rebuild=False,threads=12,oracle=True):
    anchor,routes=read_routes(cert); a=q.parse(cert['representative'])
    q.require(all(m<18 for m in a),'non-outer representative')
    mask=subgroup_masks(); block=q.apply(mask,outer(a))
    exe=prepare() if rebuild else None
    if rebuild and oracle: small_oracle(exe,routes)
    caps={}
    for case in cert['coverage']:
        cap,limit=case['tail_budget'],case['bridge_limit']
        holes={row['residual']:row for row in case['hole_witnesses']}
        q.require(len(holes)==len(case['hole_witnesses']) and len(holes)==ORDER-case['bitmap_covered'] and
                  digest(holes)==case['holes_sha256'],'incomplete hole inventory')
        for text,row in holes.items():
            z=facelets(text); tail=q.parse(row['tail']); k=row['route']
            q.require(q.apply(mask,z)==block and 0<=k<len(routes) and len(tail)<=cap,'hole or tail outside budget')
            q.require(physical_tail(z,anchor,routes[k],tail),'physical tail replay')
        if rebuild:
            tag=f'joint-replay-b{cap}-L{limit}'; dump=CACHE/(tag+'.sing')
            layers=bitmap(exe,a,routes,limit,cap,threads,tag,holes=dump)
            lines=dump.read_text('ascii').splitlines()
            q.require(layers[-1][2]==case['bitmap_covered'] and len(lines)==len(holes) and set(lines)==set(holes),
                      'complete bitmap regeneration disagrees')
        caps[str(cap)]={'bridge_limit':limit,'bitmap_covered':case['bitmap_covered'],'hole_witnesses':len(holes),
                        'entire_block':ORDER,'with_prefix_17':17+len(anchor)+cap}
    return {'coordinate':cert['coordinate'],'routes':len(routes),'reduction_length':len(anchor),'group_order':ORDER,
            'representative':cert['representative'],'tails':caps,'global_52':'OPEN','global_51':'OPEN','global_50':'OPEN'}


def audit_partial(capstone,rebuild=False,threads=12):
    """Import individually checked positive paths at the final tail budget.
    Test all positions by actual bitmap scan, including overlap with shortcuts.
    """
    from boundary_fibres import encode
    cert=read_json(CERT); anchor,routes=read_routes(cert); a=q.parse(cert['representative'])
    masks=subgroup_masks(); block=q.apply(masks,outer(a)); cap=capstone['tail_budget']
    raw=gzip.decompress((ROOT/'certificates/joint_superflip_17_inventory.sing.gz').read_bytes()).decode('ascii').splitlines()
    holes=set(raw); q.require(len(raw)==len(holes)==ORDER-capstone['bitmap_covered'] and
                              digest(raw)==capstone['inventory_sha256'],'partial inventory or digest')
    paid={}; words=[]
    frames={w:f for f,w in rotation_words().items()}
    shifted=[]; start=q.act(q.SYMBOLS,q.inverse(anchor)); original={r[3] for r in routes}
    neighbours=original|{q.apply(t,outer((m,))) for t in original for m in range(18)}
    for r in capstone['longer_routes']:
        w=q.parse(r['word']); t=q.parse(r['outer']); frame=frames.get(tuple(r['frame'])); e=outer(t)
        q.require(len(w)==len(anchor)+1 and frame is not None and all(m<18 for m in t) and e not in neighbours and
                  q.apply(q.act(start,w),frame)==q.act(q.SYMBOLS,t),'longer coupled action')
        neighbours.add(e);shifted.append((w,t,frame,e))
    def checked(v,choices,limit):
        s=v['residual']; z=facelets(s); k=v['route']; tail=q.parse(v['tail'])
        q.require(s in holes and s not in paid and 0<=k<len(choices) and len(tail)<=limit and
                  physical_tail(z,anchor,choices[k],tail),'partial physical path')
        setup=q.inverse(tail)+q.inverse(choices[k][1]);q.require(outer(setup)==z,'explicit bit setup direction')
        paid[s]=k;words.append(encode(setup) or 'I')
    for v in capstone['witnesses']: checked(v,routes,cap)
    for v in capstone['longer_witnesses']: checked(v,shifted,cap-1)
    left=holes-paid.keys()
    q.require(all(q.apply(masks,facelets(s))==block for s in left) and
              digest(left)==capstone['open_sha256'],'partial outstanding list')
    if rebuild:
        exe=prepare(); tag='joint-17-with-points'; points=CACHE/(tag+'.points')
        points.write_text(''.join(w+'\n' for w in words),encoding='ascii'); sources=CACHE/(tag+'.sources')
        write_sources(sources,[(0,t,capstone['bridge_limit']) for _,t,_,_ in routes]); dump=CACHE/(tag+'.sing')
        counts=run_bitmap(exe,a,sources,cap,threads,tag,holes=dump,explicit_file=points)
        printed=dump.read_text('ascii').splitlines()
        q.require(counts[-1][3]==len(left)==len(printed) and set(printed)==left,'merged bitmap differs')
    return {'tail_budget':cap,'bitmap_covered':capstone['bitmap_covered'],'positive_paths':len(paid),
            'extra_move_witnesses':len(capstone['longer_witnesses']),
            'covered':ORDER-len(left),'open':len(left),'complete':not left}


def shell_five_catalogue(regenerate=False):
    """Meet on the equality partition after two plus three actual moves.

    Retain endpoints for which the anchor followed by <=(cost-3) outer
    turns cannot give the same effect. The last paid move is required to be
    wide. This proposes positive paths; it is not a lower bound on solving
    the physical template when the catalogue is empty.
    """
    from slice_orbit import cubie_parities
    rows=read_json(ROOT/'results/joint_shell_transport.json')[-1]['templates']
    path=ROOT/'certificates/joint_shell_five.json'; proper={w:r for r,w in rotation_words().items()}
    saved={} if regenerate else {row['outward']:row['routes'] for row in read_json(path)}
    small=q.outer_ball(2); bags=defaultdict(list); words=[()]+[(m,) for m in range(36)]+list(product(range(36),repeat=2))
    for k in range(4):
        for w in product(range(36),repeat=k):
            if not w or w[-1]>=18: bags[partition(q.act(q.SYMBOLS,q.inverse(w)))].append(w)
    output=[]; hist=Counter();active=0;empty=[]
    for item in rows:
        a=q.parse(item['outward']); start=q.act(q.SYMBOLS,a); effects={}
        for l in words:
            x=q.act(start,l)
            for r in bags[partition(x)]:
                w=l+r; t=q.normalize(q.act(x,r)); d=len(w)
                if t is None or (t in small and len(small[t])<=d-3): continue
                if t in effects and len(effects[t])<=d: continue
                ep,cp=cubie_parities(t)
                if ep==cp: effects[t]=w
        if regenerate:
            from fibre_witnesses import two_phase
            ts=list(effects); entries=[]
            for t,p in zip(ts,two_phase([listing(t) for t in ts],22,150,12)):
                w=effects[t]; end=q.act(q.SYMBOLS,p); physical=q.act(start,w)
                f=next(f for f in q.FRAMES if q.apply(physical,f)==end)
                entries.append({'word':q.spell(w),'outer':q.spell(p),'frame':list(rotation_words()[f])})
        else: entries=saved[item['outward']]
        actual={}
        for v in entries:
            w=q.parse(v['word']); p=q.parse(v['outer']); t=outer(p); f=proper.get(tuple(v['frame']))
            q.require(3<=len(w)<=5 and w[-1]>=18 and all(m<18 for m in p) and f is not None and t not in actual and
                      q.apply(q.act(start,w),f)==q.act(q.SYMBOLS,p),'five-move template equation')
            actual[t]=len(w);hist[len(w)]+=1
        q.require(actual=={t:len(w) for t,w in effects.items()},'incomplete shell-five inventory')
        if actual:active+=1
        else:empty.append(item['outward'])
        output.append({'outward':item['outward'],'routes':entries})
    if regenerate:
        from run import write_json
        write_json(path,output)
    return {'template_count':len(rows),'active':active,'empty':empty,'by_length':{str(k):v for k,v in sorted(hist.items())}}


def shell_four(cert):
    """Extra same-entry first-return words for the physical three-move shell."""
    templates=read_json(ROOT/'results/joint_shell_transport.json')[-1]['templates']
    required={row['outward'] for row in templates}
    q.require(len(cert)==24 and {row['outward'] for row in cert}==required,'shell-four template list')
    small=q.outer_ball(1); proper={w:r for r,w in rotation_words().items()}; hist=Counter();active=0
    for row in cert:
        start=q.act(q.SYMBOLS,q.parse(row['outward'])); seen=set()
        for v in row['routes']:
            w=q.parse(v['word']); t=q.parse(v['outer']); r=proper.get(tuple(v['frame'])); effect=outer(t)
            q.require(3<=len(w)<=4 and all(m<18 for m in t) and r is not None and effect not in seen and
                      (effect not in small or len(small[effect])>len(w)-3),'non-improving shell candidate')
            q.require(q.apply(q.act(start,w),r)==q.act(q.SYMBOLS,t),'shell-four sticker identity')
            seen.add(effect); hist[len(w)]+=1
        active+=bool(seen)
    return {'template_count':len(cert),'with_additional_effects':active,
            'witnesses_by_route_length':{str(k):v for k,v in sorted(hist.items())}}


def shell_layer_coverage():
    """Cover part of EVERY raw third-layer fibre by the same argument.

    Each orientation/transport equation is a bijection on residuals. Distinct
    raw coordinates are disjoint, so orbit multiplicities count covered lifts
    on this shell, independently of how many longer paths visit those lifts.
    """
    lifts=lift_stage_orbits()
    levels=transport_shells(); templates=levels[-1]['templates']
    detours=read_json(ROOT/'certificates/joint_shell_five.json'); sf=outer(q.SF_WORD)
    extras={r['outward'] for r in shell_block_audit(read_json(ROOT/'certificates/joint_shell_blocks.json')) if r['complete']}
    mask=subgroup_masks(); one={mask}|{q.apply(mask,outer((i,))) for i in range(18)}
    q.require(len(one)==5,'one-step H neighbourhood')
    totals={c:[0,0,0,0] for c in (20,21,22)}; outputs=[]
    for template,row in zip(templates,detours):
        q.require(template['outward']==row['outward'],'misaligned physical template')
        moves=[(3,bytes(range(54)))]+[(len(q.parse(r['word'])),inverse_perm(outer(q.parse(r['outer'])))) for r in row['routes']]
        best={}
        for cost,ti in moves:
            for price,ball in ((cost,{mask}),(cost+1,one)):
                for v in ball:
                    k=q.apply(v,ti);best[k]=min(best.get(k,price),price)
        summary={}
        for cap,v in totals.items():
            full={key for key,c in best.items() if c+18<=cap}
            almost={key for key,c in best.items() if c+17<=cap}-full
            if cap==22 and row['outward'] in extras:
                extra=q.apply(mask,sf);q.require(extra not in full,'shell overlap');full.add(extra);almost.discard(extra)
            mult=template['raw_classes_assigned'];v[0]+=len(full);v[1]+=len(full)*mult
            v[2]+=len(almost);v[3]+=len(almost)*mult
            summary[str(cap)]={'full':len(full),'additional_except_at_most_264':len(almost)}
        outputs.append({'outward':row['outward'],'raw_multiplicity':mult,'budgets':summary})
    return {'raw_rotation_lifts':lifts,'raw_coordinates':sum(t['raw_classes_assigned'] for t in templates),'templates':len(templates),
            'per_coset':ORDER,'representatives':outputs,'totals':{str(cap):{'template_full_blocks':a,'raw_full_blocks':b,
            'full_residuals':b*ORDER,'additional_template_near_blocks':c,'additional_raw_near_blocks':d,
            'certified_in_near_blocks_at_least':d*(ORDER-264),'with_prefix_17_plus_13':30+cap}
            for cap,(a,b,c,d) in totals.items()}}


def shell_block_audit(blocks,rebuild=False,threads=12):
    """A 22-turn solution from an actual three-step template saves one move
    on every longer entry that uses that suffix with the specified residual.
    """
    records=read_json(ROOT/'certificates/joint_shell_four.json'); shell_four(records)
    catalogue={r['outward']:r['routes'] for r in records}; proper={w:f for f,w in rotation_words().items()}
    mask=subgroup_masks(); sfkey=q.apply(mask,outer(q.SF_WORD)); summary=[]
    for row in blocks:
        a=q.parse(row['outward']); rr=[(q.inverse(a),(),q.I)]+[(q.parse(r['word']),q.parse(r['outer']),
             proper[tuple(r['frame'])]) for r in catalogue[row['outward']]]
        holes=set(row['open']);filled=set(); cap=row['cap']
        for item in row['witnesses']:
            st=item['residual']; z=facelets(st); k=item['route']; tail=q.parse(item['tail'])
            q.require(0<=k<len(rr) and st not in holes and st not in filled and all(m<18 for m in tail),'shell witness fields')
            w,t,r=rr[k];start=bytes(z[i] for i in q.SYMBOLS)
            q.require(len(w)+len(tail)<=cap and q.act(q.apply(q.act(start,a+w),r),tail)==q.SYMBOLS,'shell block tail')
            filled.add(st)
        inventory=holes|filled
        q.require(len(row['open'])==len(holes) and ORDER-len(inventory)==row['bitmap_covered'] and
                  digest(inventory)==row['holes_sha256'] and all(q.apply(mask,facelets(s))==sfkey for s in inventory),
                  'shell block inventory')
        if rebuild:
            exe=prepare(); tag='joint-shell-replay-'+str(len(summary)); sources=CACHE/(tag+'.sources');dump=CACHE/(tag+'.sing')
            write_sources(sources,[(len(w)-len(a),t,row['bridge_limit']) for w,t,_ in rr]);
            layers=run_bitmap(exe,q.SF_WORD,sources,cap-len(a),threads,tag,holes=dump)
            lines=dump.read_text('ascii').splitlines()
            q.require(layers[-1][2]==row['bitmap_covered'] and set(lines)==inventory and len(lines)==len(inventory),
                      'shell bitmap differs')
        summary.append({'outward':row['outward'],'radius_budget':cap,'bitmap_holes':len(inventory),
                        'physical_tails':len(filled),'open':len(holes),'covered':ORDER-len(holes),'complete':not holes})
    return summary


def transfer_to_subsets(cert,blocks):
    """For each entry pull the 264-point H exception set back by one route.
    An exception with a verified alternative 17-move tail closes individually.
    This certificate targets an entire block even when the H source is unique.
    """
    from hashlib import sha256
    bundle=ROOT/'certificates'/'joint_H17_words.tsv.gz'
    text=gzip.decompress(bundle.read_bytes())
    q.require(sha256(text).hexdigest()==cert['word_list_sha256'],'strong subgroup certificate digest')
    lines=text.decode('ascii').splitlines(); hard=sorted(subgroup_tail()); mask=subgroup_masks()
    q.require(digest(hard)==cert['H_exception_sha256'],'exception index convention')
    states=[facelets(s) for s in hard]
    entries={tuple(c['coordinate']):c for c in [read_json(CERT),*blocks['entries']]}
    # The file uses residual indices within a fixed ordered H complement.
    work={};seen=set(); offset=0;stats=[]
    for record in cert['blocks']:
        coord=tuple(record['coord']); source=record['source']; cap=record['witnesses']
        if coord not in work: work[coord]=read_routes(entries[coord])
        anchor,routes=work[coord]
        q.require(0<=source<len(routes) and 0<=cap<=len(states),'H17 source index/count')
        inv=inverse_perm(routes[source][3]); key=q.apply(mask,inv)
        q.require((coord,key) not in seen,'duplicate H17 block');seen.add((coord,key))
        q.require(sum(q.apply(mask,inverse_perm(r[3]))==key for r in routes)==1,
                  'extra H17 proof overlaps a multiply-hit H block')
        allowed=set()
        for line in lines[offset:offset+cap]:
            fields=line.split('\t'); q.require(len(fields)==3,'H17 witness format')
            n,k=map(int,fields[:2]); tail=q.parse(fields[2])
            q.require(0<=n<len(states) and n not in allowed and 0<=k<len(routes) and len(tail)<=17,'H17 witness range')
            z=q.apply(states[n],inv); q.require(physical_tail(z,anchor,routes[k],tail),'H17 witness action')
            allowed.add(n)
        offset+=cap
        left=len(states)-len(allowed)
        q.require(left==record['open'],'H17 coverage count');stats.append((len(anchor),left))
    q.require(offset==len(lines),'H17 trailing lines')
    return {'blocks_attempted':len(stats),'full_by_phase_distance':{
        str(d):sum(n==d and left==0 for n,left in stats) for d in (15,16)},
        'witnesses':len(lines),'open_exceptions':sum(left for _,left in stats)}


def survey_from_lines(work,rows,lines):
    starts=[q.act(q.SYMBOLS,q.inverse(w)) for w in work]
    paths=Counter(); endpoints=defaultdict(set)
    for line in lines:
        index,*moves=map(int,line.split())
        q.require(0<=index<len(work) and len(moves)==len(work[index]) and all(0<=m<17 for m in moves),'survey path')
        w=tuple(q.S3[m] for m in moves); t=q.normalize(q.act(starts[index],w))
        q.require(t is not None and sorted(t)==list(range(54)),'invalid survey endpoint')
        endpoints[index].add(t); paths[index]+=1
    output=[]
    for i,row in enumerate(rows):
        record={'coord':[row['e'],row['c']],'depth':row['source_depth']}
        for k,key in enumerate(('last14','whole')):
            n=2*i+k
            q.require(bytes(range(54)) in endpoints[n],'survey omitted identity endpoint')
            record[key]={'words':paths[n],'distinct_effects':len(endpoints[n]),
                         'effects_sha256':digest(t.hex() for t in endpoints[n])}
        output.append(record)
    return {'alphabet':q.spell(q.S3[:17]),'entries':output}


def route_survey():
    rows=read_json(SOURCE)['sample_routes']; work=[]; tasks=[]
    for row in rows:
        whole=q.parse(row['word'])
        for depth in (14,len(whole)):
            w=whole[-depth:]; e,c=q.stage3_coord(q.act(q.I,q.inverse(w)))
            raw=sum(x<<(4*i) for i,x in enumerate(j.unrank_edge(e)))
            tasks.append(f'{raw} {c} {depth}\n'); work.append(w)
    BUILD.mkdir(exist_ok=True); table=BUILD/'joint-survey-moves.bin'; j.write_tables(table)
    out=subprocess.run([search_program(),table,'8','--positive-routes'],input=''.join(tasks),text=True,
                       stdout=subprocess.PIPE,check=True)
    return survey_from_lines(work,rows,out.stdout.splitlines())


def subgroup_tail(rebuild=False,threads=12):
    """Direct 17-step H bitmap, then use actual *outer* setups of length at most 18.
    The existing four-cube hole solutions are not used to prove a three-cube cap.
    """
    from fibre_coverage import CERT as boundary_certificate
    rows=read_json(boundary_certificate)['blocks']
    row=next(r for r in rows if r['tag']=='identity17-proof')
    q.require(row['method']=='direct' and row['direct_depth']==1 and row['budget']==18 and
              outer(q.parse(row['representative']))==bytes(range(54)), 'wrong H bitmap')
    holes={w['z']:q.parse(w['outer_setup']) for w in row['witnesses']}
    q.require(len(holes)==ORDER-row['bitmap_core'] and digest(holes)==row['complement_sha256'],
              'incomplete H tail inventory')
    for st,word in holes.items():
        q.require(all(m<18 for m in word) and len(word)<=18 and outer(word)==facelets(st),'H setup')
    if rebuild:
        dump=CACHE/'joint-H-direct17.sing'
        covered=direct_block(q.parse(row['representative']),1,17,threads,'joint-H-direct17',dump)
        lines=dump.read_text('ascii').splitlines()
        q.require(covered==row['bitmap_core'] and len(lines)==len(holes) and set(lines)==set(holes),
                  'H tail bitmap regeneration differs')
    return {st for st,w in holes.items() if len(w)>17}


def translated_blocks(data,rebuild=False,threads=12):
    """Place the subgroup H, or a coset one quotient step away, at the endpoint.

    If z*t is in H*v, z*t*v^-1 is in H. Its outer solution costs <=18.
    Every key is the colour coordinate H*v*t^-1 of the ORIGINAL residual.
    Deduplicate within each entry before summing over different entry coordinates.
    """
    hard=[facelets(st) for st in sorted(subgroup_tail(rebuild,threads))]
    extras={tuple(v['coord']):v['witnesses'] for v in read_json(ROOT/'certificates/joint_translated_holes.json')}
    mask=subgroup_masks(); outer_moves=[outer((m,)) for m in range(18)]
    shallow={mask:()}
    for m,g in enumerate(outer_moves): shallow.setdefault(q.apply(mask,g),(m,))
    q.require(len(shallow)==5,'unexpected one-step quotient ball')
    rows=[]; totals={}
    expected={tuple(c['coordinate']) for c in [read_json(CERT),*data['entries']]}
    q.require(set(extras)==expected,'unmatched transferred-H entry')
    for cert in [read_json(CERT),*data['entries']]:
        anchor,routes=read_routes(cert); depth=len(anchor)
        inverse_effects=[inverse_perm(t) for _,_,_,t in routes]
        keys={q.apply(mask,t) for t in inverse_effects}
        near={q.apply(v,t) for v in shallow for t in inverse_effects}
        sf=q.apply(mask,outer(q.SF_WORD));q.require(sf not in near,'superflip overlaps subgroup translates')
        # Within H*t^-1 use a 17-step cap except for the explicit short list.
        # A second effect reaching this same H coset uses the same small list
        # shifted by its own inverse. An empty intersection proves 17 for all.
        groups=defaultdict(list)
        for t in inverse_effects:groups[q.apply(mask,t)].append(t)
        clipped=0; ambig=0
        remaining_by_key={}
        for key,effects in groups.items():
            if len(effects)<2: continue
            ambig+=1
            left=set.intersection(*[{q.apply(g,t) for g in hard} for t in effects])
            remaining_by_key[key]=left
            if not left: clipped+=1
        seen=set()
        for item in extras[tuple(cert['coordinate'])]:
            z=facelets(item['residual']); k=item['route']; w=q.parse(item['tail']); key=q.apply(mask,z)
            q.require(key in remaining_by_key and z in remaining_by_key[key] and z not in seen and
                      0<=k<len(routes) and len(w)<=17 and physical_tail(z,anchor,routes[k],w),
                      'translated subgroup hole replay')
            seen.add(z)
        closed=sum(left<=seen for left in remaining_by_key.values())
        row={'coord':cert['coordinate'],'depth':depth,'HTM19':len(near),'HTM18':len(keys),'HTM17':closed,'HTM17_before_extra':clipped,'extra_physical_words':len(seen),
             'multiply_hit_H_blocks':ambig}
        rows.append(row)
        for cap,count in ((17,closed),(18,len(keys)),(19,len(near))):
            k=(depth,cap);totals[k]=totals.get(k,0)+count
    rows.sort(key=lambda v:v['coord'])
    return {'H_order':ORDER,'H_outer_17_inventory_remaining':len(hard),'H_outer_upper_bound':18,
            'by_entry':rows,'totals':[{'stage_depth':n,'tail_budget':c,'entry_cosets':v,
                                      'full_position_count':v*ORDER} for (n,c),v in sorted(totals.items())],
            'superflip_disjoint':True}


def aggregate_translates(base,extra):
    """The supplemental 17-step blocks have a unique H source; the base
    report counted only multiply-hit H blocks at that budget."""
    out=[]
    for row in base['totals']:
        depth,cap=row['stage_depth'],row['tail_budget']
        additional=extra['full_by_phase_distance'][str(depth)] if cap==17 else 0
        count=row['entry_cosets']+additional
        out.append({'stage_depth':depth,'tail_budget':cap,'with_prefix_17':17+depth+cap,
                    'complete_distinct_entry_cosets':count,'entry_residuals':count*ORDER})
    return out


def audit_family(data,rebuild=False,threads=12):
    survey=read_json(SURVEY)['entries']; main=read_json(CERT)
    by_coord={tuple(r['coordinate']):r for r in [main,*data['entries']]}
    q.require(len(by_coord)==len(survey)==len(data['entries'])+1,'entry catalogue duplicates')
    rows=[]
    for ref in survey:
        cert=by_coord[tuple(ref['coord'])]
        q.require(cert['representative']==main['representative'],'inconsistent residual block')
        anchor,routes=read_routes(cert)
        q.require(digest(t.hex() for _,_,_,t in routes)==ref['whole']['effects_sha256'],'incomplete surveyed endpoint set')
        r=audit(cert,rebuild and cert is not main,threads,oracle=False)
        best=min(case['with_prefix_17'] for case in r['tails'].values())
        rows.append({'coord':r['coordinate'],'depth':len(anchor),'distinct_effects':len(routes),'uniform_budget':best})
    return {'representative':main['representative'],'residuals_per_entry':ORDER,'entries':rows,
            'entry_counts_by_uniform_budget':{str(b):sum(r['uniform_budget']<=b for r in rows) for b in (50,51,52)},
            'global_52':'OPEN','global_51':'OPEN','global_50':'OPEN'}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--rebuild',action='store_true'); parser.add_argument('--regenerate-routes',action='store_true')
    parser.add_argument('--threads',type=int,default=12)
    parser.add_argument('--deep',action='store_true',help='also rescan the still-partial 17-step superflip block with individual paths inserted')
    args=parser.parse_args()
    report=audit(read_json(CERT),args.rebuild,args.threads)
    q.require(report==read_json(REPORT),'joint-route metrics differ')
    q.require(shallow_routes()==read_json(SUFFIXES),'shallow shell classification differs')
    data=read_json(FAMILY)
    q.require(transport_shells()==read_json(ROOT/'results/joint_shell_transport.json'),'shell transport differs')
    q.require(translated_blocks(data,args.rebuild,args.threads)==read_json(ROOT/'results/joint_translates.json'),'subgroup translation coverage differs')
    q.require(shell_layer_coverage()==read_json(ROOT/'results/joint_shell_coverage.json'),'global shell coverage differs')
    q.require(shell_five_catalogue()==read_json(ROOT/'results/joint_shell_five.json'),'five-turn template catalogue differs')
    q.require(shell_four(read_json(ROOT/'certificates/joint_shell_four.json'))==read_json(ROOT/'results/joint_shell_four.json'),
              'extra physical shell routes differ')
    q.require(shell_block_audit(read_json(ROOT/'certificates/joint_shell_blocks.json'),args.rebuild,args.threads)==
              read_json(ROOT/'results/joint_shell_blocks.json'),'shell block metrics differ')
    extra=transfer_to_subsets(read_json(ROOT/'certificates/joint_H17_blocks.json'),data)
    q.require(extra==read_json(ROOT/'results/joint_H17_blocks.json'),'stronger translated blocks differ')
    q.require(aggregate_translates(read_json(ROOT/'results/joint_translates.json'),extra)==
              read_json(ROOT/'results/joint_translates_combined.json'),'combined translated coverage differs')
    q.require(audit_partial(read_json(ROOT/'certificates/joint_superflip_17.json'),args.deep,args.threads)==
              read_json(ROOT/'results/joint_superflip_17.json'),'partial 17-step cover differs')
    family=audit_family(data,args.rebuild,args.threads)
    q.require(family==read_json(FAMILY_REPORT),'joint-entry block metrics differ')
    if args.regenerate_routes: q.require(route_survey()==read_json(SURVEY),'route survey differs')
    print(report, family['entry_counts_by_uniform_budget'])
