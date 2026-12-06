"""Rigorous all-position fractions by counting compatible wing matchings.

For a fixed entrance code and wing sign use the first two incidence moments
of its actual solving cuts. Combine with the *disjoint* exact cheapest-axis
layers. A lower bound on a count uses integer ceilings only.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import factorial, prod
from pathlib import Path
import argparse
import subprocess

from prefix_ball import G4,CENTRES
from prefix_joint import audit as centre_report
from research import phase2 as p
from run import BUILD, ROOT, binary, read_json, write_json

REPORT=ROOT/'results'/'matching_global.json'
MATCHINGS=prod(range(1,24,2))


def overlap_by_size(n,k):
    # A bijection from positions on one side of a cut to the other side.
    # Also crossing the second cut gives k! (n-k)! choices. The required
    # parity for the second cut changes by n-k selections. Within a block
    # swapping mates reverses parity, so an even difference keeps one half.
    if (n-k)%2:return 0
    return factorial(k)*factorial(n-k)//2


def pair_lower(ncuts,hist):
    first=ncuts*(factorial(12)//2)
    second=first+2*sum(count*overlap_by_size(12,k) for k,count in enumerate(hist))
    # For each positive integer X, 2*t*X <= X*(X-1)+t*(t+1).
    # Sum pointwise; uncovered matchings contribute zero on both sides.
    t=second//first
    qnum=(2*t+1)*first-second
    qden=t*(t+1)
    return (qnum+qden-1)//qden


def moments(depth,geometry):
    cuts=BUILD/f'phase2-returns-{depth}.txt'
    check=subprocess.check_output([binary('phase2_moments'),geometry,str(depth),cuts],text=True)
    masks=[set() for _ in p.CODES]
    for line in cuts.read_text(encoding='ascii').splitlines():
        i,h=map(int,line.split());p.require(h.bit_count()==12 and p.norm(h)==h and h not in masks[i],'invalid duplicate cut');masks[i].add(h)
    sizes=[];rows=[]
    for line in check.splitlines():
        kind,idx,*numbers=line.split();idx=int(idx);ns=list(map(int,numbers))
        if kind=='L':p.require(idx==len(sizes),'layer order');sizes.append(ns[0]);continue
        n,*hist=ns
        p.require(kind=='H' and idx==len(rows) and len(hist)==13 and n==len(masks[idx]) and hist[-1]==0 and sum(hist)==n*(n-1)//2,'bad cut-pair census')
        rows.append({'code':p.CODES[idx],'cuts':n,'intersection_by_size':hist,'matching_lower_bound':pair_lower(n,hist)})
    p.require(len(rows)==6 and len(sizes)==depth+1,'missing code or depth')
    if depth<=5:
        independent,counts=p.good_masks(depth)
        p.require(sizes==counts and all(masks[i]==independent[c] for i,c in enumerate(p.CODES)),'independent physical cuts disagree')
    return {'budget':depth,'layers':sizes,'codes':rows,'uniform_matching_lower_bound':min(r['matching_lower_bound'] for r in rows)}


def tiny_matching_check():
    # Check the oriented parity formula by enumerating labelled matchings on
    # eight actual slots for both possible prescribed parities.
    def match(seq):
        if not seq:yield ();return
        a,*remaining=seq
        for j,b in enumerate(remaining):
            for tail in match(remaining[:j]+remaining[j+1:]):yield ((a,b),)+tail
    n=4
    cuts=[sum(1<<i for i in comb) for comb in combinations(range(2*n-1),n)]
    for sign in (0,1):
        table=Counter()
        for paired in match(tuple(range(2*n))):
            allowed=[]
            for h in cuts:
                if any(((h>>i)^(h>>j))&1==0 for i,j in paired):continue
                on=[];off=[]
                for i,j in paired:
                    x,y=(i,j) if h>>i&1 else (j,i);on.append(x);off.append(y)
                if p.parity(on+off)==sign:allowed.append(h)
            table.update(combinations(allowed,2))
        p.require(all(table[a,b]==overlap_by_size(n,(a&b).bit_count()) for a,b in combinations(cuts,2)), 'matching pair parity formula')


def combine(moments):
    centre=centre_report();bins=[];previous=0
    for r in centre['best_of_three_axes']:
        total=r['centre_parity_covered'];bins.append((r['first_stage_at_most'],total-previous));previous=total
    bins.append((12,CENTRES-previous))
    # Combine all d<=6 in the first bin. For these layouts fixing the d=6
    # budget is conservative; all B>=49 have enough room for seven anyway.
    reduced={r['budget']:r['uniform_matching_lower_bound'] for r in moments}
    completions=G4//(CENTRES*MATCHINGS)
    p.require(completions*CENTRES*MATCHINGS==G4,'physical completion factor')
    result=[]
    for B in (49,50,51,52):
        count=0;rows=[]
        for d,n in bins:
            b=B-36-d
            good=MATCHINGS if b>=7 else (reduced[b] if b>=0 else 0)
            count+=n*good
            rows.append({'phase1_min':d,'layouts':n,'wing_budget':b,'matching_lower_bound':good})
        f=Fraction(count,CENTRES*MATCHINGS)
        result.append({'budget':B,'layout_matching_pairs_certified_at_least':count,
                       'visible_states_certified_at_least':count*completions,'visible_states_unaccounted_at_most':G4-count*completions,
                       'fraction_numerator':f.numerator,'fraction_denominator':f.denominator,'by_depth':rows})
    return {'all_visible_states':G4,'perfect_matchings':MATCHINGS,'visible_completions_per_layout_and_matching':completions,
            'moments':moments,'whole_cube_lower_bounds':result}


def audit(rebuild=False):
    tiny_matching_check()
    if rebuild:
        g=BUILD/'phase2-moment-geometry.txt';BUILD.mkdir(exist_ok=True)
        data=[[*p.CP[m],*p.WP[m],p.TOGGLE[m]] for m in p.P2]+[[x for x in sorted(p.TARGET_C, key=p.TARGET_C.get)]]
        g.write_text(''.join(' '.join(map(str,row))+'\n' for row in data),encoding='ascii');note=[moments(d,g) for d in range(7)]
    else:
        note=read_json(REPORT)['moments']
        for row in note:
            for record in row['codes']:
                p.require(pair_lower(record['cuts'],record['intersection_by_size'])==record['matching_lower_bound'],'incorrect moment bound')
            p.require(row['uniform_matching_lower_bound']==min(r['matching_lower_bound'] for r in row['codes']),'wrong worst code')
    return combine(note)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--rebuild',action='store_true');parser.add_argument('--write-reference',action='store_true');args=parser.parse_args()
    result=audit(args.rebuild or args.write_reference)
    if args.write_reference:write_json(REPORT,result)
    else:p.require(result==read_json(REPORT),'moment coverage mismatch')
    for r in result['whole_cube_lower_bounds']:
        print(r['budget'],r['visible_states_certified_at_least'],float(100*Fraction(r['fraction_numerator'],r['fraction_denominator'])))
