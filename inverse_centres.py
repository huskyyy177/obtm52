"""Check inverse transfer on legal, labelled lifts and real centre blocks."""
from collections import Counter
from itertools import permutations, product
from math import factorial, prod
import argparse

from boundary import inverse_perm
from research import interface as q
from run import ROOT, read_json, write_json
from research.phase2 import parity

SLOTS=tuple(i for i,(v,_) in enumerate(q.STICKERS) if sum(abs(k)==3 for k in v)==1)
CENTRE_CYCLE="Rw Bw L U' Uw U' F' Rw R' F U Uw' F' R Rw' F U L' Bw' Rw'"

def audit():
    # The pullback convention is x*p=x[p[i]]. Validate an actual OBTM word
    # for the invisible three-cycle before inverting either representative.
    h=q.act(q.I,q.parse(CENTRE_CYCLE));target=bytearray(q.I)
    target[5],target[6],target[9]=6,9,5
    q.require(h==target,'centre-cycle word does not realize (5,6,9)')
    a=q.P[q.parse('Rw')[0]];b=q.apply(h,a)
    q.require(q.apply(q.FACE,a)==q.apply(q.FACE,b),'unequal forward colours')
    frames={q.apply(q.FACE,r) for r in q.FRAMES}
    ball=frames|{q.apply(s,p) for s in frames for p in q.P}
    invb=q.apply(q.FACE,inverse_perm(b))
    q.require(q.apply(q.FACE,inverse_perm(a)) in ball and invb not in ball,'one-step counterexample')
    w=q.P[q.WIDE2]; blocks=[tuple(i for i in SLOTS if q.FACE[i]==c) for c in range(6)]
    matrix=[[sum(q.FACE[w[i]]==d for i in block) for d in range(6)] for block in blocks]
    # Under each outer generator every fixed-face centre block maps onto itself.
    q.require(all(set(p[i] for i in block)==set(block) for p in q.P[:18] for block in blocks),'outer centre frame')
    # Construct all ordered choices of a 2-out-of-4 subset on each side.
    # Even representatives exist: composition with a swap inside one half
    # preserves the colouring signature and reverses total sign.
    factors=[]
    for block in blocks:
        col=tuple(q.FACE[w[i]] for i in block)
        options={tuple(col[i] for i in perm) for perm in permutations(range(4))}
        factors.append(sorted(options))
    signatures=set(product(*factors)); sizes=[len(f) for f in factors]
    full=24**6//2;stabilizer=prod(factorial(n) for row in matrix for n in row)//2
    q.require(len(signatures)*stabilizer==full,'orbit-stabilizer')
    # Conjugation transports an oriented cycle on the three centre slots.
    # All 2*C(24,3) such cycles generate the even centre permutations.
    def canonical(t):return min(t,t[1:]+t[:1],t[2:]+t[:2])
    triples=[(5,6,9)];seen=set(triples)
    for t in triples:
        for p in q.P:
            u=canonical(tuple(p[j] for j in t))
            if u not in seen:seen.add(u);triples.append(u)
    q.require(len(seen)==4048,'incomplete orbit of oriented centre triples')
    corners=tuple(sorted({v for v,n in q.STICKERS if all(abs(i)==3 for i in v)}))
    corner_slots=[next(i for i,(v,_) in enumerate(q.STICKERS) if v==c) for c in corners]
    for p in q.P:
        cp=[corners.index(q.STICKERS[p[i]][0]) for i in corner_slots]
        q.require(parity([SLOTS.index(p[i]) for i in SLOTS])==parity(cp),'centre/corner parity')
    return {'pure_centre_3cycles_by_conjugacy':len(seen),'centre_slots':list(SLOTS),'intersection_matrix':matrix,'component_signature_counts':sizes,
            'even_centre_relabellings':full,'intersection_order':stabilizer,'stabilizer_index':len(signatures),
            'cycle_word':CENTRE_CYCLE,'counterexample':{'base':'Rw','cycle':[5,6,9],
            'raw_rotations':len(frames),'one_move_ball_with_frames':len(ball),
            'nearest_hamming_distance':min(sum(a!=b for a,b in zip(invb,s)) for s in ball)}}

def listed_inverse_replays():
    import gzip
    import hashlib
    cert=ROOT/'certificates'/'hard_depth20.tsv.gz'
    data=gzip.decompress(cert.read_bytes())
    q.require(hashlib.sha256(data).hexdigest()==read_json(ROOT/'results/hard_depth20.json')['certificate_text_sha256'],
              'hard-list certificate digest')
    framed={q.apply(q.FACE,f):inverse_perm(f) for f in q.FRAMES};rows=Counter();failure=None
    for line in data.decode('ascii').splitlines()[1:]:
        _,_,_,outer,word=line.split('\t');v=q.parse(word)
        a=q.act(q.I,q.inverse(q.parse(outer))+(q.WIDE2,));p=q.act(q.I,v)
        endpoint=q.apply(a,p);frame=framed[q.apply(q.FACE,endpoint)];u=q.apply(p,frame)
        d=q.apply(a,u);ai=inverse_perm(a)
        exact=q.apply(ai,inverse_perm(u));conjugate=q.apply(q.apply(ai,inverse_perm(d)),a)
        q.require(exact==conjugate and q.apply(q.FACE,d)==q.FACE,'inverse word or free frame mismatch')
        ok=q.apply(q.FACE,exact)==q.FACE;rows[len(v),ok]+=1
        if not ok and failure is None:failure=outer
    return {'canonical_outer_lift_only':True,'listed_forward_positions':sum(rows.values()),
            'successful_inverse_replays_by_cost':{str(k):v for (k,b),v in sorted(rows.items()) if b},
            'failed_replays':sum(v for (_,b),v in rows.items() if not b),'first_failure_outer_word':failure}

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--write-reference',action='store_true');p.add_argument('--hard',action='store_true');args=p.parse_args()
    if args.hard:
        r=listed_inverse_replays();path=ROOT/'results'/'inverse_hard.json'
        if args.write_reference:write_json(path,r)
        else:q.require(r==read_json(path),'inverse replay reference mismatch')
        print(r);raise SystemExit
    r=audit()
    if args.write_reference:write_json(ROOT/'results'/'inverse_centres.json',r)
    else:q.require(r==read_json(ROOT/'results'/'inverse_centres.json'),'reference mismatch')
    print(r['intersection_order'],r['stabilizer_index'],r['counterexample'])
