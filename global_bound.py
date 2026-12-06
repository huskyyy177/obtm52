"""Global OBTM interface experiment; no samples can certify a diameter."""
from __future__ import annotations

import argparse
from collections import Counter
import hashlib
from math import factorial

from boundary import classify, inverse_perm
from research import interface as q
from run import BUILD, DATA as L12, ROOT, read_json, write_json

DATA=L12.with_name('global_source.json')
DATA_SHA='f68873ed54728469acb576545eb0ad361d62e96c063797dfb15aa3de8d362643'
H_SIZE=factorial(8)*3**7*factorial(12)*2**11//2


def load_source():
    q.require(hashlib.sha256(DATA.read_bytes()).hexdigest()==DATA_SHA,'source digest')
    return read_json(DATA)


def raw_layers(layers,target):
    cap=target-17
    return [{'stage3_distance':d,'allowed_outer_tail':cap-d,'saving_needed':d+20-cap,
             'cells':row['cells'],'raw_coords':row['raw']} for row in layers
            if (d:=row['d'])+20>cap]


def check_fixed_routes(rows):
    # e=c=0 for EVERY legal reduced cube; moving backwards by w gives the
    # same projection for all lifts because projected moves are invertible.
    sf=q.act(q.I,q.SF_WORD)
    q.require(q.apply(q.FACE,sf)==q.SUPERFLIP and q.stage3_coord(sf)==(0,0),'superflip')
    hist=Counter()
    for r in rows:
        w=q.parse(r['word']); d=r['source_depth']
        q.require(len(w)==d and set(w)<=set(q.S3) and w[-1]>=18,'stage-3 word')
        target=r['e'],r['c']
        for z in (sf,q.I):
            start=q.act(z,q.inverse(w))
            q.require(q.stage3_coord(start)==target and q.act(start,w)==z,'raw lift replay')
        hist[d]+=1
    return dict(sorted(hist.items()))


def check_last_step():
    targets={q.normalize(q.act(q.SYMBOLS,(m,))) is not None for m in q.S3 if m<18}
    q.require(targets=={True},'outer turn breaks reduction')
    wide=[m for m in q.S3 if m>=18]; conjugates={q.apply(q.apply(inverse_perm(r),q.P[q.WIDE2]),r)
                                                    for r in q.FRAMES}
    q.require(len(wide)==6 and conjugates=={q.P[m] for m in wide},'six half-block conjugates')


def verified_macros(rows):
    root=q.normalize(q.SYMBOLS); moves={root:(1,(q.WIDE2,))}
    for row in rows:
        v,u=q.parse(row['return']),q.parse(row['outer'])
        q.require(v and u and all(m<18 for m in u),'not an outer expression')
        a=q.normalize(q.act(q.SYMBOLS,(q.WIDE2,)+v)); b=q.normalize(q.act(q.SYMBOLS,u))
        q.require(a==b and a is not None,'incorrect return for symbolic lifts')
        if a not in moves or len(v)<moves[a][0]: moves[a]=len(v),v
    return moves


def branch_check(ball,k,returns,budget,diameter=20):
    """Sufficient criterion; ball must be the exact full HTM ball B(k).

    For any d>budget-1 use the state p after the first k moves of an
    optimal outer solution. Matching the entire sphere is sufficient, not
    necessary. Short lengths d<k must be checked on their own sphere.
    """
    q.require(0<=k<=5 and diameter>=0 and budget>=1,'invalid bounds')
    layers=Counter(map(len,ball.values()))
    q.require(layers==dict(enumerate((1,18,243,3240,43239,574908)[:k+1])),'incomplete prefix ball')
    cases=[]
    for d in range(budget,diameter+1):
        t=min(k,d); cap=budget-d+t
        prefixes=[(p,w) for p,w in ball.items() if len(w)==t]
        good=sum(p in returns and returns[p][0]<=cap for p,_ in prefixes)
        witness=next((q.spell(w) for p,w in prefixes if p not in returns or returns[p][0]>cap),None)
        cases.append({'residual_htm_distance':d,'prefix_length':t,'allowed_return_cost':cap,
                      'prefix_states':len(prefixes),'covered':good,'unresolved':len(prefixes)-good,
                      'first_unresolved':witness})
    return {'boundary_budget':budget,'prefix_depth':k,'branches':cases,
            'all_proved_by_prefix_test':all(r['unresolved']==0 for r in cases)}


def experiment():
    source=load_source(); check_last_step(); routes=check_fixed_routes(source['sample_routes'])
    cat=classify(5); moves=verified_macros(cat['improving_macros']); ball=q.outer_ball(5)
    out={'metric':'OBTM; whole-cube rotations free','published_bound_used':53,
         'source_version_doi':source['version_doi'],'local_recomputed_full_stage3_bfs':False,
         'legal_three_cube_states_in_one_boundary_family':H_SIZE,
         'upstream_routes_replayed_with_identity_and_superflip':routes,'targets':{}}
    for target in (53,52,51):
        # 17 prefix moves and at most 15 stage-3 moves before the final Uw2.
        b=target-17-15; check=branch_check(ball,5,moves,b)
        out['targets'][str(target)]={'target':target,'sufficient_uniform_boundary_bound':b,
            'unresolved_stage3_layers_before_boundary_test':raw_layers(source['layers'],target),
            'boundary_prefix_test':check,
            'global_status':'SUPPORTED_USING_PUBLISHED_INPUTS' if check['all_proved_by_prefix_test'] else 'UNPROVED'}
    return cat,out


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--write-reference',action='store_true',help='write reproducible catalog and report into the project')
    a=ap.parse_args(); cat,out=experiment()
    where=ROOT/'certificates' if a.write_reference else BUILD
    write_json(where/'boundary_macros5.json',cat)
    write_json((ROOT/'results' if a.write_reference else BUILD)/'global_bound.json',out)
    for name,r in out['targets'].items():
        print(f"OBTM <= {name}: {r['global_status']}")
        for branch in r['boundary_prefix_test']['branches']:
            print('  HTM',branch['residual_htm_distance'],'prefixes',branch['covered'],'/',branch['prefix_states'])


if __name__=='__main__': main()
