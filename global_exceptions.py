"""Translate a complete subgroup proof into certified parts of Q<=20 / Q<=19."""
import argparse
from collections import defaultdict
import gzip
import subprocess

from boundary import inverse_perm
from excursion_probe import orbit,replay,tables
from global_bound import H_SIZE
from half_coset import TARGET,coset_normalizer
from half_tail import CERT,build_group,check_cert
from research import interface as q
from run import ROOT,BUILD,binary,read_json,write_json


def verified_exceptions(states,idx,dist,neighbours):
    labels=check_cert(gzip.decompress(CERT.read_bytes()),idx,dist,neighbours)
    q.require(max(labels)==13,'no uniform 13 certificate')
    exceptional={h for h in states if labels[idx[h]]>12}
    rot,_=tables(); discovered=set()
    probe=read_json(ROOT/'results/excursion_probe.json')
    for row in probe['cases']:
        if row['witness'] is None:continue
        t=row['witness']; rep=bytes(row['representative']); args=[q.parse(t[k]) for k in ('prefix','excursion','suffix')]
        q.require(sum(map(len,args))<=12 and replay(*args,inverse_perm(rep) if t['rep_inverse'] else rep)==t['free_frame'],'invalid 12-step lift')
        discovered.update(orbit(rep,rot))
    q.require(discovered<=exceptional,'unexpected domain')
    return exceptional-discovered


def run_layers(depth,bad):
    moves=[q.normalize(q.act(q.SYMBOLS,(m,))) for m in range(18)]
    data=[' '.join(map(str,m)) for m in moves]+[str(len(bad))]+[' '.join(map(str,h)) for h in sorted(bad)]
    p=subprocess.run([binary('coset_exceptions'),str(depth)],input='\n'.join(data),text=True,stdout=subprocess.PIPE,check=True)
    layers=[]
    for line in p.stdout.splitlines():
        d,n,c,rem,*hist=map(int,line.split())
        q.require(d==len(layers) and len(hist)==len(bad)+1 and sum(hist)==n and hist[0]==c and
                  sum(i*f for i,f in enumerate(hist))==rem,'invalid census')
        layers.append({'depth':d,'distinct_cosets':n,'empty_intersections':c,'residual_lifts':rem,
                       'exception_intersection_size_histogram':hist})
    q.require(len(layers)==depth+1,'missing layers')
    return layers


def verify_small(states,bad,layers,n=3):
    # Independent check: enumerate all words and ALL actual K-endpoints of
    # each shortest bridge, not just a subset carried by an intersection mask.
    key=coset_normalizer(states); moves=[q.normalize(q.act(q.SYMBOLS,(m,))) for m in range(18)]
    seen=set(); frontier={bytes(range(54))}
    for d in range(n+1):
        groups=defaultdict(list)
        for x in frontier:
            j=key(x)
            if j not in seen:groups[j].append(x)
        hist=[0]*(len(bad)+1)
        for reps in groups.values():
            a=reps[0]; rem=set(bad)
            for b in reps[1:]:
                delta= q.apply(a,inverse_perm(b));rem={h for h in rem if q.apply(h,delta) in bad}
            hist[len(rem)]+=1
        q.require(hist==layers[d]['exception_intersection_size_histogram'],'independent raw-word intersection')
        seen.update(groups)
        if d<n:frontier={q.apply(x,m) for reps in groups.values() for x in reps for m in moves}


def experiment(depth):
    states,idx,dist,neighbours=build_group();bad=verified_exceptions(states,idx,dist,neighbours)
    layers=run_layers(depth,bad);verify_small(states,bad,layers,min(3,depth)); out={}
    for target,b in ((52,20),(51,19)):
        k=b-1-12
        if depth<k:continue
        full=sum(row['distinct_cosets'] for row in layers[:k])+layers[k]['empty_intersections']
        represented=sum(row['distinct_cosets'] for row in layers[:k+1])*TARGET
        proven=represented-layers[k]['residual_lifts']
        out[str(target)]={'sufficient_boundary_budget':b,'full_cosets_certified':full,
                          'boundary_states_certified':proven,'total_boundary_states':H_SIZE,
                          'outside_this_certificate':H_SIZE-proven,'global_bound_proved':proven==H_SIZE}
    return {'subgroup_states':TARGET,'unknown_at_12_obtm':len(bad),'safe_uniform_cost':13,
            'subgroup_index':H_SIZE//TARGET,'layers':layers,'targets':out}


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--depth',type=int,choices=range(8),default=7)
    p.add_argument('--write-reference',action='store_true');a=p.parse_args()
    if a.write_reference and a.depth!=7:p.error('reference includes both obligations; use depth 7')
    r=experiment(a.depth);write_json((ROOT/'results' if a.write_reference else BUILD)/'global_exceptions.json',r)
    print([(s['depth'],s['distinct_cosets'],s['empty_intersections'],s['residual_lifts']) for s in r['layers']]);print(r['targets'])
