"""A posteriori verification of the four-sphere's exceptional reduction words.
The free frame, centre polarities, and permutation signs are part of the check.
The optional CUDA table only accelerates discovery of words.
"""
import argparse
from collections import Counter
from functools import lru_cache
import gzip
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import os

from entrance_shells import emit,lines
from research import junction as j, phase2 as p, interface as q
from research.exception_stage import keys_for_layout
from research.layout_variants import detail
from research.return_geometry import sphere_reps
from research.entrance_inventory import unrank
from research.replay import deposit
from run import ROOT,BUILD,binary,read_json,write_json

CERT=ROOT/'certificates'/'stage_rescue.json.gz'
REPORT=ROOT/'results'/'stage_rescue.json'
D=BUILD/'multi-axis-tail'
VARIANTS=[0,13,23,4,8,17,31]


def terminal_data():return json.loads(gzip.decompress((ROOT/'certificates/terminal_layers.json.gz').read_bytes()))


def obligations(data):
    alt=data['alternate_axes'][3];layer=sphere_reps(4)[4];base=json.loads(gzip.decompress((ROOT/'certificates/entrance_shells.json.gz').read_bytes()))['families'][3]
    stats={};groups={};
    for i,n,*ms in alt:
        row=base[i];p.require(row[0]==i and row[2]==n==len(row)-3==len(ms)//2,'mismatched residual matching list')
        for rank,a,b in zip(row[3:],ms[::2],ms[1::2]):
            if a and b:groups[i,rank]=layer[i]
            for u in range(35):
                if a>>u&1:
                    for v in range(35):
                        if b>>v&1:stats[i,rank,u,v]=layer[i]
    return stats,groups


@lru_cache(maxsize=1)
def move_tables():return j.move_tables()


def check_word(key,word):
    ap,bp,ct=move_tables();edge,c=key;rel=[(edge>>(4*i))&15 for i in range(12)]
    p.require(0<=c<29400 and sorted(rel)==list(range(12)) and p.parity(rel)==0 and len(word)<=15,'invalid stage query')
    for m in word:
        p.require(0<=m<20,'stage alphabet');rel=[bp[m][rel[ap[m][i]]] for i in range(12)];c=ct[m][c]
    p.require(rel==list(range(12)) and c==0,'stage word does not reduce its stated coordinate')


def verify(data,certificate):
    obs,groups=obligations(data);words={};
    for edge,c,*w in certificate['stage_words']:
        key=edge,c;p.require(key not in words,'duplicate stage coordinate');check_word(key,w);words[key]=w
    entries={}
    for i,r,var,*w in certificate['entry_words']:
        p.require((i,r) in groups and (i,r,var) not in entries and len(w)<=11 and all(0<=m<36 for m in w),'entry word scope');entries[i,r,var]=w
    used=set();solved_by=Counter();fallback_layouts=0
    for key,case in obs.items():
        i,r,u,v=key;w=entries[i,r,0];ks=keys_for_layout(case,u,v,r,w)
        if all(k in words for k in ks):
            used.update(ks);solved_by[0]+=1;continue
        fallback_layouts+=1;todo=None
        for var in VARIANTS:
            w=entries.get((i,r,var));
            if w is None:continue
            mapped=detail(case,u,v,r,w)
            if todo is None:todo=set(range(len(mapped)))
            for t in list(todo):
                if mapped[t] in words:used.add(mapped[t]);todo.remove(t)
            if not todo:solved_by[var]+=1;break
        p.require(not todo,'uncovered full layout and parity')
    p.require(used<=words.keys(),'selection failed')
    return {'shell_depth':4,'entry_budget':11,'reduction_budget':15,'combined_reduction_budget':26,
            'layout_matching_triples':len(obs),'centre_matching_pairs':len(groups),'canonical_entry_triples':len(obs)-fallback_layouts,
            'alternative_entry_triples':fallback_layouts,'covered_by_last_variant':{str(k):v for k,v in sorted(solved_by.items())},
            'checked_stage_words':len(words),'all_layout_matching_triples_covered':sum(solved_by.values())==len(obs),'all_48_colour_frames_and_both_parity_choices_on_fallbacks':True}


def evidence(source):
    obs,groups=obligations(source);wordmap={}
    for var in VARIANTS:
        qr=D/f'query{var}.txt';res=D/f'solve{var}.txt'
        if not qr.exists():continue
        rows=lines(qr);ls=res.read_text().splitlines() if res.exists() else []
        p.require(len(rows)==len(ls),'incomplete stage search output')
        for (e,c,budget),line in zip(rows,ls):
            kind,count,*w=line.split();p.require(budget==15 and kind in ('MISS','HIT'),'bad search status')
            if kind=='HIT':wordmap.setdefault((e,c),list(map(int,w)))
    sourcewords={v:{(i,r):w for i,r,*w in lines(D/f'entry-{v}.txt')} for v in VARIANTS if (D/f'entry-{v}.txt').exists()}
    used={(i,r,0) for i,r in groups};sel=set()
    for (i,r,u,v),case in obs.items():
        first=keys_for_layout(case,u,v,r,sourcewords[0][i,r]);
        if all(k in wordmap for k in first):sel.update(first);continue
        left=set(range(96))
        for var,rows in sourcewords.items():
            mapped=detail(case,u,v,r,rows[i,r]);wins={t for t in left if mapped[t] in wordmap}
            if wins:used.add((i,r,var));sel.update(mapped[t] for t in wins);left-=wins
            if not left:break
        p.require(not left,'missing alternative word')
    return {'entry_words':[[i,r,var,*sourcewords[var][i,r]] for i,r,var in sorted(used)],'stage_words':[[e,c,*wordmap[e,c]] for e,c in sorted(sel)]}


def discover(workers):
    from junction import search_program
    from research.stage3_pattern import build
    source=terminal_data();obs,groups=obligations(source);jobs=D/'entry-jobs.txt';emit(jobs,([i,*case,r] for (i,r),case in sorted(groups.items())))
    pat=BUILD/'stage3-edge.u8';table=BUILD/'junction_moves.bin';j.write_tables(table)
    if not pat.exists():build(pat)
    env=os.environ|{'CUBE_STAGE_EDGE_PATTERN':str(pat),'OMP_NUM_THREADS':str(workers)}
    available=set();partial={};pending=dict(obs)
    for var in VARIANTS:
        if not pending:break
        dest=D/f'entry-{var}.txt';subprocess.run([binary('split_entry'),BUILD/'entrance-proof/geometry.txt',jobs,'4',str(var),str(workers),dest],check=True)
        entries={(i,r):w for i,r,*w in lines(dest)};cache={}
        for key,case in pending.items():
            i,r,u,v=key;w=entries[i,r];cache[key]=(keys_for_layout(case,u,v,r,w) if var==0 else detail(case,u,v,r,w))
        todo=sorted({ks[t] for key,ks in cache.items() for t in (range(len(ks)) if var==0 else partial[key]) if ks[t] not in available});qf=D/f'query{var}.txt';emit(qf,((*key,15) for key in todo));sf=D/f'solve{var}.txt'
        if todo:
            with qf.open() as f,sf.open('w') as out:subprocess.run([search_program(),table,'8' if var==0 else '7'],stdin=f,stdout=out,env=env,check=True)
            available.update(key for key,l in zip(todo,sf.read_text().splitlines()) if l.startswith('HIT '))
        else:sf.write_text('')
        for key,ks in cache.items():
            i,r,u,v=key
            if var==0:
                if all(x in available for x in ks):del pending[key];continue
                ks=detail(pending[key],u,v,r,entries[i,r]);partial[key]=range(96)
            partial[key]=[t for t in partial[key] if ks[t] not in available]
            if not partial[key]:del pending[key]
    p.require(not pending,'search left obligations')


def audit(data=None):
    raw=gzip.decompress(CERT.read_bytes());r=verify(terminal_data() if data is None else data,json.loads(raw));r['certificate_sha256']=sha256(raw).hexdigest();p.require(read_json(REPORT)==r,'stage rescue report mismatch');return r

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--rebuild',action='store_true');ap.add_argument('--publish',action='store_true');ap.add_argument('--workers',type=int,default=14);a=ap.parse_args()
    if a.rebuild:discover(a.workers)
    if a.publish:
        data=terminal_data();cert=evidence(data);raw=(json.dumps(cert,separators=(',',':'))+'\n').encode('ascii');r=verify(data,cert);r['certificate_sha256']=sha256(raw).hexdigest();CERT.write_bytes(gzip.compress(raw,mtime=0));write_json(REPORT,r)
    else:r=audit()
    print(r)
