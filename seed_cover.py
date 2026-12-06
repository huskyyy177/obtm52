"""Rebuild and verify an exhaustive avoiding-matching test at uniform entry
seeds and the all-layout centre census induced by those seeds.
"""
import argparse,subprocess
from run import BUILD,ROOT,binary,write_json,read_json
from entrance_shells import emit,lines
from research.return_geometry import sphere_reps
from research import phase2 as p
from research.seed_wave import DIR,LOGICAL,TOTAL

REPORT=ROOT/'results'/'seed_cover.json'


def make_seeds(workers):
    work=BUILD/'uniform-entrance';work.mkdir(exist_ok=True);g=BUILD/'entrance-proof';sf=g/'moment-three-sphere.txt';rc=lines(sf);actual=sorted(row[1:] for row in rc);order=work/'order3.txt';emit(order,([actual.index(row[1:])] for row in rc))
    subprocess.run([binary('shell_support'),g/'moment-three-cuts.txt',order,'8','12',str(workers),work/'strong-three.txt','800000'],check=True)


def complete_report():
    census=read_json(DIR/'census.json');strong=sorted(row for row in lines(BUILD/'uniform-entrance/strong-three.txt') if row[-1]<1024)
    p.require([r[0] for r in strong]==[0,1],'wrong uniform seeds');census['new_eight_turn_seeds']=[{'sphere_index':i,'projection':sphere_reps(3)[3][i],'cuts_within_eight':n,'residual_after_support':left} for i,n,left in strong]
    census['index_logical_sha256']=LOGICAL;census['distances_sha256']=TOTAL;census['geodesic_census_from_two_seeds']=read_json(DIR/'progress.json')
    return census


def audit(r=None):
    if r is None:r=read_json(REPORT)
    ref=read_json(ROOT/'data/phase1_distance_check.json')['tables'][0];p.require(ref['sha256']==r['distances_sha256']==TOTAL,'distance table provenance');p.require(r['index_logical_sha256']==LOGICAL,'index provenance')
    p.require(r['budgets']==[52,51,50,49] and r['min_depths']==list(range(7,13)),'layout classes');l12=read_json(ROOT/'results/axis_tail.json');raw=read_json(ROOT/'results/entrance_shells.json')['global_lower_coverage'][0]['by_depth'];sizes=[row[1] for row in raw[1:]];p.require(sum(sizes)+raw[0][1]==l12['unlabelled_split_triples_with_parity'],'layout universe')
    arrays=r['layouts_with_uniform_entry'];p.require(len(arrays)==4 and all(len(arr)==len(sizes) and all(0<=a<=b for a,b in zip(arr,sizes)) for arr in arrays),'layout census');p.require(all(all(a>=b for a,b in zip(aa,bb)) for aa,bb in zip(arrays,arrays[1:])),'budget monotonicity')
    W=r['weighted'];p.require(W['seeds_by_uniform_entry_cost']=={'7':6,'8':31,'9':363},'seed base');hist=W['counts_in_order_16_15_14_13'];p.require(len(hist)==13 and all(i==k and len(row)==4 and all(0<=v<=ref['histogram'][i] for v in row) and row==sorted(row,reverse=True) for k,(i,*row) in enumerate(hist)),'one-axis counts');p.require(arrays[0][-1]==sizes[-1] and hist[11][1]==1402287,'boundary checks')
    p.require([(e['sphere_index'],tuple(e['projection']),e['cuts_within_eight'],e['residual_after_support']) for e in r['new_eight_turn_seeds']]==[(0,(255,65280,23,0),953570,734),(1,(255,65280,29,0),885901,983)],'seed residuals');return r

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--rebuild',action='store_true');ap.add_argument('--publish',action='store_true');ap.add_argument('--workers',type=int,default=12);a=ap.parse_args()
    if a.rebuild:
        from research import seed_wave,weighted_entrance,weighted_census
        make_seeds(a.workers);seed_wave.propagate();weighted_entrance.run();weighted_census.count_union()
    if a.publish or a.rebuild:
        proposed=audit(complete_report());
        if a.publish:write_json(REPORT,proposed)
        else:p.require(proposed==read_json(REPORT),'rebuilt centre census disagrees')
    print(audit()['layouts_with_uniform_entry'])
