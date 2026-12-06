"""Recover a concrete reduction word for any wing matching in a certified family."""
import argparse
import csv
import gzip
import json
from pathlib import Path

from research import phase2 as ph
from research.replay import word_transfer

ROOT=Path(__file__).resolve().parent


def suffix(code,h):
    c=next(c for c,k in ph.TARGET_C.items() if k==code)
    start=(ph.UD,c,0,h); front={start:()}; visited={start}
    for depth in range(5):
        fresh={}
        for (b,c,p,h),word in front.items():
            if b==ph.UD and c in ph.TARGET_C and p==0 and h==ph.H0: return word
            if depth==4: continue
            for m in ph.P2:
                succ=(ph.norm(ph.CW[m](b),ph.OTHER),ph.norm(ph.CW[m](c),ph.RL),
                      p^ph.TOGGLE[m],ph.norm(ph.EW[m](h)))
                if succ not in visited:
                    visited.add(succ); fresh[succ]=word+(m,)
        front=fresh
    raise ValueError('good cut does not admit a four-move completion')


def solve(rec,pairs):
    p=rec['initial_wing_parity']; cuts=set(ph.legal_cuts(pairs,p)); goods,_=ph.good_masks(4)
    case=rec['axes'],rec['four_center_halves'],p
    with gzip.open(ROOT/'certificates'/(rec['id']+'.tsv.gz'),'rt',encoding='ascii') as f:
        rows=csv.reader(f,delimiter='\t'); next(rows)
        for row in rows:
            axis,*word=map(int,row)
            code,t=word_transfer(case,axis,word); back=ph.lookup(tuple(t.index(i) for i in range(24)))
            h=next((v for v in sorted(goods[code]) if ph.norm(back(v)) in cuts),None)
            if h is not None: break
        else: raise ValueError('no reduction for this matching in the supplied certificate')
    a,b,c=case[0][axis],case[0][(axis+1)%3],case[1][axis]
    moved=a
    for m in word: moved=ph.CW[m](moved)
    frame={255:(24,35),65280:(18,29),ph.RL:()}[moved]
    finish=suffix(code,h)
    # Distinguish all 24 wings, not just the twelve unlabeled pairs.
    ep=[0]*24
    for i,(l,r) in enumerate(pairs): ep[l],ep[r]=i,i+12
    if ph.parity(ep)!=p:
        l,r=pairs[0]; ep[l],ep[r]=ep[r],ep[l]
    initial=ep.copy()
    for m in (*word,*frame,*finish):
        after=[0]*24
        for i,j in enumerate(ph.WP[m]): after[j]=ep[i]
        ep=after; a,b,c=ph.CW[m](a),ph.CW[m](b),ph.CW[m](c)
    check_edge=(len({v%12 for v in ep[:12]})==12 and sum(v>=12 for v in ep[:12])%2==0)
    ph.require(check_edge and ph.parity(ep)==0 and a==ph.RL and ph.norm(b,ph.OTHER)==ph.UD
               and ph.norm(c,ph.RL) in ph.TARGET_C, 'full-wing replay misses phase 3')
    return {'family':rec['id'],'initial_wing_permutation':initial,'phase1':[ph.MOVES[m] for m in word],
            'free_frame':{255:'z',65280:'y',ph.RL:'identity'}[moved],
            'phase2':[ph.MOVES[m] for m in finish], 'counted_moves':len(word)+len(finish),
            'phase3_entry_checked':True,'final_wing_permutation':ep}


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--family',default='r0_a0_s7')
    ap.add_argument('--matching',type=Path,help='JSON list of twelve [position,position] pairs (0..23)')
    args=ap.parse_args()
    records=json.loads((ROOT/'results'/'families.json').read_text(encoding='ascii'))
    rec=next((r for r in records if r['id']==args.family),None)
    if rec is None: ap.error('unknown family')
    pairs=(json.loads(args.matching.read_text(encoding='utf-8')) if args.matching else
           json.loads((ROOT/'results'/'fixed_endpoint.json').read_text())['missed_matching'])
    print(json.dumps(solve(rec,pairs),indent=2))
