"""Exhaustive residual covers on right cosets K*a of the half-turn subgroup."""
from __future__ import annotations

import argparse
from array import array
from collections import Counter

from boundary import inverse_perm
from global_bound import H_SIZE, verified_macros
from research import interface as q
from run import BUILD, ROOT, read_json, write_json

TARGET=663552


def build_group():
    half=[q.normalize(q.act(q.SYMBOLS,(m,))) for m in (1,4,7,10,13,16)]
    zero=bytes(range(54)); states=[zero]; idx={zero:0}; dist=bytearray([0]); nexts=array('I')
    for i,x in enumerate(states):
        for g in half:
            y=q.apply(x,g); j=idx.get(y)
            if j is None:
                j=len(states); idx[y]=j; states.append(y); dist.append(dist[i]+1)
            nexts.append(j)
    q.require(len(states)==TARGET and len(nexts)==6*TARGET,'half-turn group order')
    return states,idx,dist,nexts


def distinct_right_cosets(words,idx):
    # K*a=K*b iff a*b^-1 belongs to K. Even two different long words can
    # denote the same coset, so never count them without this check.
    reps=[]
    for w in words:
        a=q.normalize(q.act(q.SYMBOLS,w))
        if not any(q.apply(a,inverse_perm(b)) in idx for _,b in reps): reps.append((w,a))
    return reps


def coset_normalizer(group):
    """Canonical representative of K*x for pullback permutations x.

    Instead of trying 663552 left multipliers, stabilize successive VALUES
    of x. Choose the smallest value in its orbit and keep only the stabilizer
    of that value for the next step. The stabilizers are easy to store in a
    fixed chain if we work on inv(x): right multiplication of inv(x) by K
    permutes its POSITIONS. At a fixed base position choose the smallest
    available value, then fix that position. No hashes used as equality.
    """
    group=list(group); chain=[]
    while len(group)>1:
        # A nonidentity permutation moves some position.
        base=next(i for i,v in enumerate(group[-1]) if i!=v)
        maps={}; smaller=[]
        for g in group:
            maps.setdefault(g[base],g)
            if g[base]==base: smaller.append(g)
        q.require(len(smaller)*len(maps)==len(group),'orbit-stabilizer product')
        chain.append((base,maps)); group=smaller
    def key(x):
        z=inverse_perm(x)
        for base,maps in chain:
            i=min(maps,key=z.__getitem__)
            if i!=base: z=q.apply(z,maps[i])
        return z # canonical inverse; equality iff K*x = K*y
    return key


def all_uniform_cosets(key,macros,diam):
    """All cosets certified by ONE listed return + outer bridge + diam(K)."""
    # g*t*b in K iff g is in K*inv(b)*inv(t). Bridge inverses run over
    # the same HTM ball as the bridges. K need not be normal.
    ball=q.outer_ball(4); bridge={}
    for b,w in ball.items():
        k=key(b)
        if k not in bridge or len(w)<bridge[k][0]: bridge[k]=len(w),b
    def enough(budget):
        fast=set(); direct=set()
        for t,(cost,_) in macros.items():
            r=budget-diam-cost
            if r<0: continue
            ti=inverse_perm(t)
            for d,b in low[r]:
                k=key(q.apply(b,ti)); fast.add(k)
                if cost==1: direct.add(k)
        return {'fully_certified_cosets':len(fast),'without_shortcuts':len(direct),
                'fully_certified_boundary_states':len(fast)*TARGET,
                'other_cosets_not_certified_by_this_strategy':H_SIZE//TARGET-len(fast)}
    low={r:[(d,b) for d,b in bridge.values() if d<=r] for r in range(5)}
    return {str(b):enough(b) for b in (19,20)}


def cover_one(word,a,macros,idx,dist,nexts):
    # Starts are h*a*Uw2. Returning by v implements t; an optional short
    # outer bridge b gives h*(a*t*b), inside K if a*t*b belongs to K.
    # With gamma=a*t*b this gives cost(v)+len(b)+d_K(h^-1,gamma).
    # The BFS vertex is x=h^-1, and its right-Cayley distance from gamma
    # is |gamma^-1*x|=|(h*gamma)^-1|. Putting the source at gamma^-1
    # and looking up h would measure |gamma*h|, which can differ.
    # For equal costs store one witness per source; general multi-source BFS
    # handles different source offsets. No guessed 3x3 distance is used.
    seeds={0:1+len(word)} # undo Uw2, then undo the coset representative
    witnesses={0:((q.WIDE2,),q.inverse(word))}
    bridges=q.outer_ball(1)
    for t,(cost,v) in macros.items():
        at=q.apply(a,t)
        for b,w in bridges.items():
            gamma=q.apply(at,b)
            if gamma in idx:
                j=idx[gamma]
                if cost+len(w)<seeds.get(j,255):
                    seeds[j]=cost+len(w); witnesses[j]=v,w
    # The identity seed already gives an upper bound for each vertex.
    base=1+len(word); upper=bytearray(d+base for d in dist)
    cap=max(upper); buckets=[array('I') for _ in range(cap+1)]
    for j,c in seeds.items():
        if c<upper[j]: upper[j]=c; buckets[c].append(j)
    for c,queue in enumerate(buckets[:-1]):
        for j in queue:
            if upper[j]!=c: continue
            for k in range(6*j,6*j+6):
                v=nexts[k]
                if upper[v]>c+1:
                    upper[v]=c+1; buckets[c+1].append(v)
    # Local Bellman equality certifies this PARTICULAR translated-ball cover
    # (not physical optimality). It rejects a spuriously shortened distance.
    for j,c in enumerate(upper):
        expected=min(seeds.get(j,255),1+min(upper[nexts[k]] for k in range(6*j,6*j+6)))
        q.require(c==expected,'invalid weighted coverage label')
    # Cross-check source costs on physical lifts, including the free rotation
    # between a return and its outer bridge. Compare to the BFS at x=h^-1.
    half=[q.normalize(q.act(q.SYMBOLS,(m,))) for m in (1,4,7,10,13,16)]
    for hw in ((1,4),(1,4,7)):
        h=q.normalize(q.act(q.SYMBOLS,hw)); hinv=inverse_perm(h); costs=[]
        for j,(v,b) in witnesses.items():
            at=q.normalize(q.act(q.SYMBOLS,hw+word+(q.WIDE2,)+v))
            q.require(at is not None,'return failed to pair symbolic lift')
            endpoint=q.apply(at,q.normalize(q.act(q.SYMBOLS,b)))
            q.require(idx[q.apply(hinv,endpoint)]==j,'wrong physical source action')
            n=idx[endpoint]; costs.append(seeds[j]+dist[n])
            while n:
                k=next(k for k in range(6) if dist[nexts[6*n+k]]+1==dist[n]); n=nexts[6*n+k]
                endpoint=q.apply(endpoint,half[k])
            q.require(endpoint==bytes(range(54)),'physical source path fails')
        q.require(upper[idx[hinv]]==min(costs),'BFS label differs from physical finish costs')
    h=Counter(upper)
    return {'representative':q.spell(word),'distinct_sources':len(seeds),'worst_certified_cost':max(h),
            'cost_histogram':sorted(h.items()),'uncovered_at_19':sum(n for c,n in h.items() if c>19),
            'uncovered_at_20':sum(n for c,n in h.items() if c>20)}


def experiment():
    states,idx,dist,nexts=build_group()
    cat=read_json(ROOT/'certificates'/'boundary_macros5.json'); macros=verified_macros(cat['improving_macros'])
    words=[q.parse(s) for s in ('','U','U R','U R F','U R F D','U R F D L','U R F D L B')]
    reps=distinct_right_cosets(words,idx)
    rows=[cover_one(w,a,macros,idx,dist,nexts) for w,a in reps]
    key=coset_normalizer(states)
    q.require(len({key(a) for _,a in reps})==len(rows),'right coset normalizer')
    full=H_SIZE//TARGET; q.require(full*TARGET==H_SIZE,'group index')
    return {'subgroup_order':TARGET,'restricted_distance_layers':sorted(Counter(dist).items()),
            'total_right_cosets':full,'pairwise_distinct_tested':len(rows),'rows':rows,
            'fully_certified_among_seven':{str(b):sum(r[f'uncovered_at_{b}']==0 for r in rows) for b in (19,20)},
            'all_cosets_one_return_outer_bridge_and_uniform_half_turn_finish':all_uniform_cosets(key,macros,max(dist)),
            'global_certificate':False}


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__); ap.add_argument('--write-reference',action='store_true')
    a=ap.parse_args(); r=experiment(); write_json((ROOT/'results' if a.write_reference else BUILD)/'half_cosets.json',r)
    for row in r['rows']:
        print(row['representative'] or 'identity',row['distinct_sources'],row['worst_certified_cost'],
              row['uncovered_at_19'],row['uncovered_at_20'])
