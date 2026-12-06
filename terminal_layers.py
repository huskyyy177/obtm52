"""Certificates for the complete outer centre layer, Byun's depth-11 detour list,
shorter entry trials, and the three-axis residuals on the first four shells.
--publish ingests local physical searches; --rebuild reruns them from distances.
The default checks the portable certificate, its counts and integer fractions.
"""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
import subprocess
from zipfile import ZipFile
from fractions import Fraction

from entrance_shells import emit, lines
from matching_global import MATCHINGS
from prefix_ball import CENTRES, G4
from research import phase2 as p
from research.entrance_inventory import PACKAGES
from research.return_geometry import geometry, sphere_reps, symmetries
from run import BUILD, ROOT, DATA, L12_SHA, binary, read_json, write_json

CERT=ROOT/'certificates'/'terminal_layers.json.gz'
REPORT=ROOT/'results'/'terminal_layers.json'
WORK=BUILD/'terminal-cover'
HARD=BUILD/'layer11'
LOW=BUILD/'lower-entry'
ALT=BUILD/'multi-axis-tail'
GEO=BUILD/'entrance-proof'/'geometry.txt'
RETURN=GEO.with_name('end-cuts.txt')
SHORT=WORK/'short3.txt'
TRANS=WORK/'transport3.txt'


def fail_ids():
    f=BUILD/'P1_53_OBTM_verification_1_main.zip'
    p.require(sha256(f.read_bytes()).hexdigest()==PACKAGES['1_main'],'unrecognized depth-11 archive')
    with ZipFile(f) as z: raw=z.read('P1_53_OBTM_verification/fail_list.txt')
    out=sorted(int(row.split()[0]) for row in raw.splitlines());p.require(len(out)==len(set(out))==24290,'wrong detour list')
    return out,sha256(raw).hexdigest()


def canonical_sphere(write=False):
    from audit import CP,EP,SIG
    layers=sphere_reps(3);maps={};actions=symmetries()
    for i,(a,b,c,q) in enumerate(layers[3]):
        for sc,sw in actions:
            v=sc(a);key=(v,p.norm(sc(b),p.FULL^v),p.norm(sc(c),v),q)
            maps.setdefault(key,(i,[sw(1<<j).bit_length()-1 for j in range(24)]))
    rows=[[j,*key,i,*perm] for j,(key,(i,perm)) in enumerate(sorted(maps.items()))]
    p.require(len(rows)==14568,'incomplete three-sphere');sf=WORK/'sphere3.txt'
    if write:
        WORK.mkdir(parents=True, exist_ok=True)
        GEO.parent.mkdir(parents=True, exist_ok=True)
        emit(TRANS,rows); emit(WORK/'raw3.txt',(r[:5] for r in rows));emit(sf,((3,*x) for x in layers[3]))
        geometry(GEO)
    p.require(rows==lines(TRANS),'transport must map representative TO named endpoint')
    p.require(lines(GEO)[:36]==[[*c,*e,s] for c,e,s in zip(CP,EP,SIG)],'literal TPR moves disagree')
    return sf


def call(command,log=None,env=None):
    if log is None:subprocess.run(command,check=True,env=env)
    else:
        with log.open('w') as stream:subprocess.run(command,check=True,stdout=stream,env=env)


def compute_cover(cases,words,budget,depth,out,workers):
    call([binary('family_cuts'),GEO,RETURN,cases,words,str(budget),str(depth),str(workers),out,TRANS,SHORT,'spatial'])


def rebuild(workers):
    for f in (WORK,HARD,LOW,ALT,GEO.parent):f.mkdir(parents=True,exist_ok=True)
    sf=canonical_sphere(True);call([binary('return_meet'),GEO,'7',sf,'3',SHORT],WORK/'suffix.log')
    call([binary('full_return_cuts'),GEO,'6',RETURN],WORK/'root.log')
    p.require(sha256(DATA.read_bytes()).hexdigest()==L12_SHA,'source L12 digest')
    call([binary('axis_tail'),DATA,BUILD/'axes']);outer=lines_after_header(BUILD/'axes/representatives.tsv')
    emit(WORK/'all12.txt',([i,*r[2:]] for i,r in enumerate(outer)))
    ids,_=fail_ids();emit(HARD/'hard-ids.txt',([x] for x in ids));call([binary('phase1_decode'),HARD/'hard-ids.txt',HARD/'hard-dense.txt'])
    emit(HARD/'all.txt',([i,*r[1:]] for i,r in enumerate(lines(HARD/'hard-dense.txt'))))
    from research.fetch_phase1 import TOTAL
    from hashlib import file_digest
    table=BUILD/'phase1-all-distances.nibble'
    with table.open('rb') as f:p.require(file_digest(f,'sha256').hexdigest()==TOTAL,'input centre table digest')
    def routes(cases,words,cap,extra):
        call([binary('phase1_routes'),table,GEO,cases,words,str(cap),str(extra),str(workers),WORK/'raw3.txt','3'])
    for name,base,casefile,worddir,cap,extra in [('far12',WORK,'all12.txt','all-words3',10000,0),('hard11',HARD,'all.txt','all-words',3000,2)]:
        cases=base/casefile;words=base/worddir;routes(cases,words,cap,extra);one=base/'all-16-1.txt';compute_cover(cases,words,16,1,one,workers)
        pending={r[0] for r in lines(one) if r[-1]>=1024};retry=base/'retry.txt';emit(retry,(r for r in lines(cases) if r[0] in pending));out=base/'all-16-3.txt'
        if pending:compute_cover(retry,words,16,3,out,workers)
        else:emit(out,[])
        rows=lines(cases)
        for tag,chosen,limit,budgets in [(name,[rows[i*(len(rows)-1)//19] for i in range(20)],120000,(14,15)),(name+'-128',[rows[i] for i in range(0,len(rows),len(rows)//128)][:128],65000,(15,))]:
            jobs=LOW/(tag+'.txt');emit(jobs,chosen);dst=LOW/(tag if tag==name else tag+'-words');routes(jobs,dst,limit,2)
            for budget in budgets:compute_cover(jobs,dst,budget,2,LOW/f'{tag}-{budget}.txt',workers)
    layers=sphere_reps(4);core=json.loads(gzip.decompress((ROOT/'certificates/entrance_shells.json.gz').read_bytes()))['families']
    for k in range(1,5):
        jobs=ALT/f'cases{k}.txt';emit(jobs,([i,*layers[k][i],n,*r] for i,_,n,*r in core[k-1] if n));call([binary('alternate_matchings'),GEO,jobs,str(k+6),str(workers),ALT/f'alts{k}.txt'])


def lines_after_header(path):return [list(map(int,row.split())) for row in path.read_text(encoding='ascii').splitlines()[1:]]


def from_workspace(with_census=True):
    canonical_sphere();ids,checksum=fail_ids();outer=lines_after_header(BUILD/'axes/representatives.tsv');hard=lines(HARD/'hard-dense.txt');p.require([r[0] for r in hard]==ids,'dense extraction')
    groups={}
    for name,base,cases,reference in [('far12',WORK,'all12.txt',[r[2:] for r in outer]),('hard11',HARD,'all.txt',[r[1:] for r in hard])]:
        rr=lines(base/cases);p.require(rr==[[i,*r] for i,r in enumerate(reference)],'wrong representative geometry')
        groups[name]={'first':sorted(lines(base/'all-16-1.txt')),'retry':sorted(lines(base/'all-16-3.txt'))}
    probes={}
    for name in ('far12','hard11'):
        for tag,budgets in [(name,(14,15)),(name+'-128',(15,))]:
            expected=sorted(r[0] for r in lines(LOW/(tag+'.txt')))
            for b in budgets:
                rows=sorted(lines(LOW/f'{tag}-{b}.txt'));p.require([r[0] for r in rows]==expected,'missing shorter-budget job');probes[f'{tag}/{b}']=rows
    return {'version':1,'outer':outer,'detour':hard,'detour_member_sha256':checksum,'families':groups,'shorter':probes,
            'alternate_axes':[sorted(lines(ALT/f'alts{k}.txt')) for k in range(1,5)],'spatial_census':read_census() if with_census else None}


def read_census():
    f=WORK/'spatial-counts.txt'
    records=[l.split() for l in f.read_text(encoding='ascii').splitlines()]
    p.require([(a,int(d)) for a,d,n in records]==[('S',i) for i in range(7,13)]+[('R',11)],'spatial census layers')
    return {'short_by_depth':{d:int(n) for a,d,n in records if a=='S'},'depth11_with_certified_axis':int(records[-1][2])}


def rebuild_census(data):
    jobs=[]
    for name,rows in [('far12',data['outer']),('hard11',data['detour'])]:
        good={r[0] for key,table in data['shorter'].items() if key.startswith(name) and key.endswith('/15') for r in table if r[-1]<1024}
        jobs.extend([*r[-4:],12 if name=='far12' else 11,15 if i in good else 16] for i,r in enumerate(rows))
    f=WORK/'spatial-census.txt';emit(f,jobs);call([binary('prefix_joint'),BUILD/'phase1-all-distances.nibble',f],WORK/'spatial-counts.txt')


def check_family(dataset,name):
    first=dataset['families'][name]['first'];retry=dataset['families'][name]['retry'];n=len(dataset['outer' if name=='far12' else 'detour']);p.require([r[0] for r in first]==list(range(n)),'one row per representative')
    pending={i:(count,raw) for i,count,raw,left in first if left>=1024};p.require([r[0] for r in retry]==sorted(pending),'retry set mismatch');max_left=0
    for i,count,raw,left in first+retry:
        p.require(count>0 and 0<=left<=raw<=1352078,'invalid residual counts')
        if left<1024:max_left=max(max_left,left)
    for i,count,raw,left in retry:p.require((count,raw)==pending[i] and left<1024,'unsolved or changed retry')
    return {'representatives':n,'accepted_first':n-len(pending),'accepted_retry':len(pending),'prefixes':sum(r[1] for r in first),'maximum_final_residual_cuts':max_left}


def alternate_summary(levels):
    old=json.loads(gzip.decompress((ROOT/'certificates/entrance_shells.json.gz').read_bytes()))['families'];result=[]
    for k,rows in enumerate(levels,1):
        pending={i:n for i,_,n,*r in old[k-1] if n};p.require([r[0] for r in rows]==sorted(pending),'missing shell rows');maximum=total=nonempty=0
        for i,n,*masks in rows:
            p.require(n==pending[i] and len(masks)==2*n and all(0<=v<1<<35 for v in masks),'bad secondary-axis mask');joint=[0]*(35*35)
            for a,b in zip(masks[::2],masks[1::2]):
                if a and b:
                    for u in range(35):
                        if a>>u&1:
                            for v in range(35):joint[35*u+v]+=(b>>v)&1
            worst=max(joint);maximum=max(maximum,worst);total+=sum(joint);nonempty+=bool(worst)
        result.append({'depth':k,'representatives_with_candidates':nonempty,'worst_full_layout_missing_matchings':maximum,'layout_matching_triples':total})
    return result


def report(data,stage_closed=False):
    p.require(sha256(DATA.read_bytes()).hexdigest()==L12_SHA and [r[:2] for r in data['outer']]==lines_after_header(DATA),'outer census')
    p.require(sum(r[1] for r in data['outer'])==835104 and len(data['detour'])==24290,'fixed-axis counts')
    p.require([r[0] for r in data['detour']]==sorted({r[0] for r in data['detour']}),'duplicate detour ids')
    summaries={s:check_family(data,s) for s in data['families']};alts=alternate_summary(data['alternate_axes']);short={}
    for name in ('far12','hard11'):
        n=len(data['outer' if name=='far12' else 'detour']);allids=set();short[name]={}
        for tag,bs,expected in [(name,(14,15),[k*(n-1)//19 for k in range(20)]),(name+'-128',(15,),list(range(0,n,n//128))[:128])]:
            for b in bs:
                rows=data['shorter'][f'{tag}/{b}'];p.require([r[0] for r in rows]==expected and all(w>0 and 0<=left<=raw<=1352078 for _,w,raw,left in rows),'short-budget census')
                success={i for i,_,_,left in rows if left<1024};short[name][f'{tag}/{b}']={'tried':len(rows),'certified':len(success)}
                if b==15:allids|=success
        short[name]['distinct_at_15']=len(allids)
    from seed_cover import audit as verify_seeds
    verify_seeds();from hard_partition import audit as verify_partition
    weighted=verify_partition();bins=read_json(ROOT/'results/entrance_shells.json')['global_lower_coverage']; hist=read_json(ROOT/'results/axis_tail.json')['exactly_k_axes_at_12'];whole=[]
    for row in bins:
        B=row['budget'];hit=0;by=[]
        for d,layouts,b,good in row['by_depth']:
            if b==6:good=max(good,MATCHINGS-alts[-1]['worst_full_layout_missing_matchings'])
            if B==52 and (d==12 or (stage_closed and d==10)):good=MATCHINGS
            if stage_closed and 4<=d and d+42<=B:good=MATCHINGS
            census=data['spatial_census'];all_guaranteed=0
            if B==52 and d==11:all_guaranteed=census['depth11_with_certified_axis']
            if B==51:all_guaranteed=census['short_by_depth'].get(str(d),0)
            if 7<=d<=12:
                enhanced=weighted['layouts_with_uniform_entry'][52-B][d-7];p.require(enhanced>=all_guaranteed,'certified axis lost in union');all_guaranteed=enhanced
            p.require(0<=all_guaranteed<=layouts,'overcounted colour layouts')
            hit+=(layouts-all_guaranteed)*good+all_guaranteed*MATCHINGS;by.append([d,layouts,good,all_guaranteed])
        f=Fraction(hit,CENTRES*MATCHINGS);states=G4*f;p.require(states.denominator==1,'visible completions');pct=hit*100_000_000//(CENTRES*MATCHINGS)
        whole.append({'budget':B,'classes_by_minimum_depth':by,'at_least_states':int(states),'at_most_unaccounted':G4-int(states),'fraction':[f.numerator,f.denominator],'percent_lower_truncated_6':f'{pct//1000000}.{pct%1000000:06d}'})
    return {'metric':'OBTM','global_52':'OPEN','global_51':'OPEN','global_50':'OPEN','stage3_plus_outer':36,
        'depth12':summaries['far12'],'depth11_detour':summaries['hard11'],'source_depth11_total':860329718,'layouts_with_any_axis_at_12':sum(hist[1:]),
        'three_axes_at_12':hist[3],'spatial_census':data['spatial_census'],'lower_budget_trials':short,'three_axis_shells':alts,'whole_cube':whole,
        'independent_suffix_cuts_to_7':5617572,'three_shell_physical_endpoints':14568,'stage4_residuals_certified':stage_closed}


def audit():
    raw=gzip.decompress(CERT.read_bytes());data=json.loads(raw);ref=read_json(REPORT);stage_closed=False
    stage=ROOT/'results'/'stage_rescue.json'
    if stage.exists():
        from stage_rescue import audit as stage_audit
        stage_closed=stage_audit(data)['all_layout_matching_triples_covered']
    computed=report(data,stage_closed);computed['certificate_sha256']=sha256(raw).hexdigest();p.require(ref==computed,'terminal layer report mismatch');return computed


def publish():
    data=from_workspace();raw=(json.dumps(data,separators=(',',':'))+'\n').encode('ascii');CERT.write_bytes(gzip.compress(raw,compresslevel=6,mtime=0));closed=False
    if (ROOT/'results/stage_rescue.json').exists():
        from stage_rescue import audit as stage_audit
        closed=stage_audit(data)['all_layout_matching_triples_covered']
    r=report(data,closed);r['certificate_sha256']=sha256(raw).hexdigest();write_json(REPORT,r);return r

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--rebuild',action='store_true');ap.add_argument('--publish',action='store_true');ap.add_argument('--workers',type=int,default=12);opt=ap.parse_args()
    if opt.rebuild:
        rebuild(opt.workers);rebuild_census(from_workspace(False))
        if not opt.publish:
            p.require(from_workspace()==json.loads(gzip.decompress(CERT.read_bytes())),'rebuilt layer certificate disagrees')
    r=publish() if opt.publish else audit();print(r['depth12'],r['depth11_detour'],r['three_axis_shells'][-1]);print([(x['budget'],x['percent_lower_truncated_6']) for x in r['whole_cube']])
