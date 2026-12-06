"""Count exactly which full centre/wing-parity layouts have a cheap axis.

--rebuild scans the authenticated published enhanced phase-1 distance table.
The small local reverse balls through radius 7 and the independent all-axes
L12 intersection check the two ends of the same computation.
"""
import argparse
import hashlib
from fractions import Fraction
import subprocess
from pathlib import Path

from prefix_ball import G4,CENTRES
from research import interface as q
from run import BUILD, ROOT, binary, read_json, write_json

REPORT=ROOT/'results'/'prefix_joint.json'
SOURCE=ROOT/'data'/'phase1_distance_check.json'
TABLE_HASH='c7dc31621c3b6b398bd223dd5cd768d11d510eafcab10375900309dbe4b771c2'
SOURCE_HASH='ed039fe740836c8d778d06f5d5a78d2db2e8a854501c03d6803320d7f6f0f5cb'


def checked_histogram():
    q.require(hashlib.sha256(SOURCE.read_bytes()).hexdigest()==SOURCE_HASH,'metadata digest')
    table=read_json(SOURCE)['tables'][0]
    q.require(table['target_kind']==0 and table['sha256']==TABLE_HASH,'wrong phase-1 table')
    hist=table['raw_orbit_weighted_histogram']
    q.require(len(hist)==13 and sum(hist)*1225==3*CENTRES,'axis incidence totals')
    return hist


def make_report(raw,unions):
    q.require(raw==checked_histogram() and sorted(unions)==list(range(6,12)),'layer or coverage mismatch')
    earlier=read_json(ROOT/'results/prefix_ball.json'); result=[];last=0
    for k,(covered,missing) in sorted(unions.items()):
        one=sum(raw[:k+1])
        q.require(covered+missing==CENTRES and last<=covered and one*1225<=3*covered and covered<=one*1225,
                  'overlap or nesting mismatch')
        if k in (6,7):q.require(covered==earlier[str(k)]['centre_parity_covered'],'independent BFS differs')
        if k==11:q.require(missing==read_json(ROOT/'results/axis_tail.json')['exactly_k_axes_at_12'][3],'L12 intersection differs')
        fraction=Fraction(covered,CENTRES); number=G4*fraction
        q.require(number.denominator==1,'visible fibre count')
        result.append({'first_stage_at_most':k,'uniform_obtm_bound':k+43,'centre_parity_covered':covered,
                       'centre_parity_remaining':missing,'visible_states_covered':int(number),
                       'visible_states_remaining_by_this_test':G4-int(number),
                       'fraction_numerator':fraction.numerator,'fraction_denominator':fraction.denominator})
        last=covered
    return {'metric':'OBTM modulo proper rotations','whole_cube_positions':G4,'all_centre_parity_layouts':CENTRES,
            'source_table_sha256':TABLE_HASH,'one_axis_layers':raw,'best_of_three_axes':result}


def audit(table=None):
    if table is None:
        expected=read_json(REPORT);union={r['first_stage_at_most']:(r['centre_parity_covered'],r['centre_parity_remaining']) for r in expected['best_of_three_axes']}
        got=make_report(expected['one_axis_layers'],union);q.require(got==expected,'stored arithmetic');return got
    with table.open('rb') as f:q.require(hashlib.file_digest(f,'sha256').hexdigest()==TABLE_HASH,'distance table digest')
    text=subprocess.check_output([binary('prefix_joint'),table],text=True)
    raw={};unions={}
    for line in text.splitlines():
        kind,depth,*ns=line.split();d=int(depth)
        if kind=='D':
            q.require(d not in raw and len(ns)==1,'duplicate or invalid depth');raw[d]=int(ns[0])
        else:
            q.require(kind=='U' and d not in unions and len(ns)==2,'duplicate or invalid union');unions[d]=tuple(map(int,ns))
    q.require(sorted(raw)==list(range(13)),'missing layer')
    return make_report([raw[d] for d in range(13)],unions)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--rebuild',action='store_true');p.add_argument('--write-reference',action='store_true')
    p.add_argument('--table',type=Path,default=BUILD/'phase1-all-distances.nibble');opt=p.parse_args()
    report=audit(opt.table if opt.rebuild or opt.write_reference else None)
    if opt.write_reference:write_json(REPORT,report)
    else:q.require(report==read_json(REPORT),'phase1 axes replay mismatch')
    for r in report['best_of_three_axes']:print(r['uniform_obtm_bound'],r['centre_parity_covered'],r['centre_parity_remaining'],flush=True)
