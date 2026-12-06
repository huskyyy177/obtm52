"""Certified entrance exceptions and all-position lower coverage fractions.

Run without flags to check the arithmetic, all stored ranks, and the shell
partition. --rebuild recomputes the searches from physical moves and the four
Byun archives in build/. --write-reference publishes an actual rebuilt result.
"""
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import argparse
import gzip
import json
import subprocess

from matching_global import MATCHINGS, pair_lower
from prefix_ball import CENTRES, G4
from research import phase2 as p
from research.entrance_inventory import PACKAGES, audit_inventory, write_ranks, unrank
from research.entrance_routes import routes
from research.return_geometry import geometry, move, sphere_reps, symmetries, targets_with_cuts
from run import BUILD, ROOT, binary, read_json, write_json

REPORT=ROOT/'results'/'entrance_shells.json'
CERT=ROOT/'certificates'/'entrance_shells.json.gz'


def lines(path):
    return [list(map(int,line.split())) for line in path.read_text(encoding='ascii').splitlines()]


def emit(path,rows):
    path.write_text(''.join(' '.join(map(str,row))+'\n' for row in rows),encoding='ascii',newline='\n')


def check_ranks(rows):
    for i,original,remaining,*ranks in rows:
        p.require(remaining==len(ranks)<=original and ranks==sorted(set(ranks)) and all(0<=r<MATCHINGS for r in ranks),'invalid residual list')
    p.require([r[0] for r in rows]==list(range(len(rows))),'residual lists out of order')


def ordinary_sphere_file(levels,path):
    emit(path,((depth,*x) for depth,layer in enumerate(levels) for x in layer))


def descent_transfers(levels,depth,syms):
    """Each raw destination is taken back to the frame of its representative."""
    images={}
    for i,(a,b,c,sign) in enumerate(levels[depth-1]):
        for cp,wp in syms:
            push=tuple(wp(1<<j).bit_length()-1 for j in range(24))
            inv=tuple(push.index(j) for j in range(24));ca=cp(a)
            key=ca,p.norm(cp(b),p.FULL^ca),p.norm(cp(c),ca),sign
            images.setdefault(key,(i,inv))
    p.require(len(images)==[18,69,1065,14568][depth-1], 'wrong raw shell cardinality')
    for i,x in enumerate(levels[depth]):
        for m in range(36):
            y=move(x,m)
            if y in images:
                j,inv=images[y]
                yield [depth,i,1,j,*(inv[k] for k in p.WP[m])]


def minimum_moment_certified(cuts,counts,cost,initial,work):
    """Certify every representative against the current worst bound.

    A prefix of a cut family proves a lower bound for its full union as
    well. Only rows that fail this test need their full quadratic moment.
    The block order and prefix size are deterministic.
    """
    sizes={i:n for i,n in lines(counts)};targets=sorted(sizes,key=lambda i:(sizes[i],i))
    exe=binary('cut_moments');directory=work/'moment-blocks';directory.mkdir(exist_ok=True)
    handles={}
    try:
        for i in targets:handles[i]=(directory/f'{i}.txt').open('w',encoding='ascii',newline='\n')
        with cuts.open('rb') as source:
            for line in source:
                i,mask,d=line.split();handles[int(i)].write('0 '+mask.decode()+' '+d.decode()+'\n')
    finally:
        for f in handles.values():f.close()
    best=None;covered=0;full=0;least=None
    for i in targets:
        file=directory/f'{i}.txt'
        limit=min(sizes[i],14000) if best is not None else sizes[i]
        while True:
            if limit==sizes[i]:sub=file
            else:
                # Even spacing across the entire sorted family, including both ends.
                raw=file.read_bytes().splitlines(keepends=True); sub=directory/'sample.txt'
                sub.write_bytes(b''.join(raw[j*(len(raw)-1)//(limit-1)] for j in range(limit)))
            _,n,*hist=map(int,subprocess.check_output([exe,sub,str(cost)],text=True).split());value=pair_lower(n,hist)
            if value>= (best if best is not None else initial) or limit==sizes[i]:break
            limit=min(sizes[i],2*limit)
        if limit==sizes[i]:full+=1
        if best is None or value<best:best=value;least=(i,n,hist)
        covered+=1
    p.require(covered==len(sizes),'missing moment block');i,n,hist=least
    return {'rows':covered,'worst_index':i,'cuts':n,'intersection_by_size':hist,'at_least':best,'full_moment_rows':full,'initial_cut_prefix':14000}


def run_to_file(arguments,log):
    with log.open('w',encoding='ascii') as stream:
        subprocess.run(arguments,check=True,stdout=stream)


def moment_table(path,minimum,maximum):
    data={}
    for b in range(minimum,maximum+1):
        text=subprocess.check_output([binary('cut_moments'),path,str(b)],text=True)
        rows=[list(map(int,l.split())) for l in text.splitlines()]
        def lower(row):
            i,n,*hist=row
            p.require(len(hist)==13 and hist[-1]==0 and sum(hist)==n*(n-1)//2, 'cut-pair inventory')
            return pair_lower(n,hist)
        worst=min(rows,key=lower)
        data[str(b)]={'rows':len(rows),'worst_index':worst[0],'cuts':worst[1],'intersection_by_size':worst[2:],'at_least':lower(worst)}
    return data


def direct_candidates(work,level,layer,rows,selected,geom,workers):
    """Rows left out of selected retain their rigorously inherited exceptions."""
    folder=work/f'meet-{level}';folder.mkdir(exist_ok=True);exe=binary('return_meet');verify=binary('exception_returns')
    pending=[r for r in rows if r[1] in selected]
    result={i:[i,k,k,*ranks] for _,i,_,k,*ranks in rows}
    def solve(batch):
        case=folder/str(batch[0][1]);case.mkdir(exist_ok=True);s=case/'sphere.txt';r=case/'candidates.txt'
        emit(s,((level,*layer[row[1]]) for row in batch))
        emit(r,((level,j,1,row[3],*row[4:]) for j,row in enumerate(batch)))
        c=case/'cuts.txt';out=case/'open.txt'
        run_to_file([exe,geom,str(level+6),s,str(level),c],case/'counts.txt')
        subprocess.run([verify,'--shell',str(level),s,c,r,out],check=True)
        checked=lines(out);p.require(len(checked)==len(batch),'missing direct checks')
        for j,(answer,row) in enumerate(zip(checked,batch)):
            p.require(answer[:2]==[j,row[3]],'meet candidate numbering');result[row[1]]=[row[1],*answer[1:]]
    batches=[pending[j:j+4] for j in range(0,len(pending),4)]
    with ThreadPoolExecutor(max_workers=workers) as pool:list(pool.map(solve,batches))
    return [result[i] for i in sorted(result)]


def combine(shell_info,moments):
    old=read_json(ROOT/'results'/'matching_global.json')
    bounds={r['budget']:r['uniform_matching_lower_bound'] for r in old['moments']}
    for raw,tab in moments.items():
        k=int(raw)
        for cost,row in tab.items():
            n=row['cuts'];hist=row['intersection_by_size']
            p.require(sum(hist)==n*(n-1)//2 and pair_lower(n,hist)==row['at_least'],'stored moment arithmetic')
            b=int(cost)-k;bounds[b]=max(bounds.get(b,0),row['at_least'])
    bounds[6]=MATCHINGS-shell_info[-1]['maximum_unresolved']
    # Every bin in the prior joint-axis census has d>=6, except d<=6
    # grouped conservatively at 6. There b>=7 for all four budgets.
    result=[]
    for oldrow in old['whole_cube_lower_bounds']:
        hit=0;by=[]
        for row in oldrow['by_depth']:
            b=row['wing_budget'];good=MATCHINGS if b>=7 else bounds[b]
            by.append([row['phase1_min'],row['layouts'],b,good]);hit+=row['layouts']*good
        total=CENTRES*MATCHINGS;f=Fraction(hit,total);states=f*G4;p.require(states.denominator==1,'visible completions')
        result.append({'budget':oldrow['budget'],'by_depth':by,'visible_states_certified_at_least':int(states),
                       'visible_states_unaccounted_at_most':G4-int(states),'fraction':[f.numerator,f.denominator],
                       'percent_truncated_6':f'{(hit*100000000//total)//1000000}.{(hit*100000000//total)%1000000:06d}'})
    return result


def physical_example(layers, exceptions):
    x=layers[3][300];p.require(1067604517 in exceptions[2][300][3:], 'missing three-sphere obstruction')
    h=2347481;rank=226342471;w=[11,14,24,14,25,18,17,24,0];p.require(h in set(p.legal_cuts(unrank(rank),x[-1])), 'positive example cut parity')
    y=x;v=h
    for m in w:y=move(y,m);v=p.norm(p.EW[m](v))
    p.require((*y,v) in targets_with_cuts() and len(w)==9,'physical example misses entry')
    return {'centre':list(x),'absent_at_9_rank':1067604517,'absent_pairs':unrank(1067604517),
            'covered_rank':rank,'initial_cut':h,'physical_word':[p.MOVES[m] for m in w], 'target':[*y,v]}


def report(levels,lists,inventory,moments,exact_ids):
    summary=[]
    for level,layer in enumerate(levels[1:],1):
        rows=lists[level-1]; check_ranks(rows);p.require(len(layer)==len(rows),'wrong shell count')
        unresolved=[r[2] for r in rows]
        summary.append({'depth':level,'budget_to_entry':level+6,'representatives':len(layer),
                        'all_pairings_covered':unresolved.count(0),'maximum_unresolved':max(unresolved),
                        'sum_unresolved_over_representatives':sum(unresolved),
                        'directly_rechecked_nonempty_candidates':exact_ids[level-1],
                        'worst_representative':layer[unresolved.index(max(unresolved))]})
    return {'metric':'OBTM','upstream_archive_sha256':PACKAGES,'matching_count':MATCHINGS,'visible_states':G4,
            'chosen_opposite_axis':True,'inventory':inventory,'centre_shells':summary,'moments':moments,
            'global_lower_coverage':combine(summary,moments),'nine_turn_example':physical_example(levels,lists),'global_diameter_52':'OPEN'}


def rebuild(workers):
    work=BUILD/'entrance-proof';work.mkdir(exist_ok=True);geom=work/'geometry.txt';geometry(geom)
    levels=sphere_reps(4);syms=symmetries();sf=work/'spheres.txt';ordinary_sphere_file(levels,sf)
    returns=work/'end-cuts.txt';run_to_file([binary('full_return_cuts'),geom,'6',returns],work/'end.log')
    restricted=work/'standard.txt'; moves=work/'standard-geometry.txt'
    emit(moves,[[*p.CP[m],*p.WP[m],p.TOGGLE[m]] for m in p.P2]+[list(p.TARGET_C)])
    run_to_file([binary('phase2_moments'),moves,'6',restricted],work/'standard.log')
    inventory=audit_inventory(work,returns,restricted)
    lists=[];moments={};exact_ids=[]
    for d in range(1,5):
        rf=work/f'routes-{d}.txt'
        if d==1:
            emit(rf,((1,i,n,c,*t) for i,x in enumerate(levels[1]) for n,c,t in routes(x,1)))
        else:emit(rf,descent_transfers(levels,d,syms))
        residual=work/f'via-{d}.txt'
        subprocess.run([binary('entrance_cover'),work,rf,str(d),residual,str(d-1)],check=True)
        inherited=lines(residual);threshold=200 if d==4 else 0;selected={i for _,i,_,n,*r in inherited if n>threshold}
        if d<=2:
            cuts=work/f'cuts-{d}.txt';out=work/f'full-{d}.txt'
            run_to_file([binary('full_return_cuts'),geom,str(d+6),cuts,sf,str(d)],work/f'full-{d}.log')
            subprocess.run([binary('exception_returns'),'--shell',str(d),sf,cuts,residual,out],check=True);rows=lines(out)
            moments[str(d)]=moment_table(cuts,d+1,d+5)
            if d==1:
                cross=work/'check-meet-7.txt';run_to_file([binary('return_meet'),geom,'7',sf,'1',cross],work/'check-meet-7.log')
                p.require(sha256(cross.read_bytes()).digest()==sha256(cuts.read_bytes()).digest(),'independent seven-turn enumerations differ')
        else:
            rows=direct_candidates(work,d,levels[d],inherited,selected,geom,workers)
            if d==3:
                # Use the same deterministic order as the separately runnable reference enumeration.
                order=sorted(range(len(levels[d])),key=lambda i:len(routes(levels[d][i],d)))
                sphere=work/'moment-three-sphere.txt';emit(sphere,((3,*levels[d][i]) for i in order));cuts=work/'moment-three-cuts.txt'
                run_to_file([binary('return_meet'),geom,'8',sphere,'3',cuts],work/'moment-three.log')
                moments['3']=moment_table(cuts,4,7)
                moments['3']['8']=minimum_moment_certified(cuts,work/'moment-three.log',8,0,work)
        lists.append(rows);exact_ids.append(len(selected));check_ranks(rows)
        for i,n,k,*r in rows:write_ranks(work/f'sphere{d}-bad-{i}.u64',r)
    return report(levels,lists,inventory,moments,exact_ids),lists


def audit():
    stats=read_json(REPORT);raw=gzip.decompress(CERT.read_bytes());p.require(sha256(raw).hexdigest()==stats['exception_certificate_sha256'],'residual certificate digest')
    data=json.loads(raw);levels=sphere_reps(4)
    p.require(data['representative_order']=='lexicographic physical (A,B,C,p)' and stats['matching_count']==MATCHINGS,'wrong coordinate universe')
    rebuilt=report(levels,data['families'],stats['inventory'],stats['moments'],[row['directly_rechecked_nonempty_candidates'] for row in stats['centre_shells']]);rebuilt['exception_certificate_sha256']=stats['exception_certificate_sha256']
    p.require(json.loads(json.dumps(rebuilt))==stats,'entrance-shell report mismatch');return stats


def publish(stats,lists):
    raw=(json.dumps({'representative_order':'lexicographic physical (A,B,C,p)','families':lists},separators=(',',':'))+'\n').encode('ascii')
    stats['exception_certificate_sha256']=sha256(raw).hexdigest();CERT.write_bytes(gzip.compress(raw,mtime=0));write_json(REPORT,stats)


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--rebuild',action='store_true');ap.add_argument('--write-reference',action='store_true');ap.add_argument('--workers',type=int,default=8);args=ap.parse_args()
    if args.write_reference or args.rebuild:
        p.require(1<=args.workers<=32,'worker count');stats,lists=rebuild(args.workers)
        if args.write_reference:publish(stats,lists)
        else:
            reference=audit();expected=gzip.decompress(CERT.read_bytes());p.require(json.loads(expected)['families']==lists,'rebuilt rank inventories differ');stats['exception_certificate_sha256']=sha256(expected).hexdigest();p.require(json.loads(json.dumps(stats))==reference,'rebuilt report differs')
    else:stats=audit()
    for r in stats['global_lower_coverage']:print(r['budget'],r['percent_truncated_6'],r['visible_states_certified_at_least'])
