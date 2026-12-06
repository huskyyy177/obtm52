"""Full-state certificate for finishing the half-turn subgroup with HTM excursions."""
import argparse
from array import array
from collections import Counter
import gzip
import hashlib
from pathlib import Path
import subprocess

from half_coset import TARGET, build_group
from research import interface as q
from run import BUILD, ROOT, binary, read_json, write_json

CERT=ROOT/'certificates'/'half_tail.tsv.gz'
HALF=(1,4,7,10,13,16)


def build_seeds(idx,dist,wordfile):
    moves=[q.normalize(q.act(q.SYMBOLS,(m,))) for m in range(18)]
    seeds={}
    with wordfile.open(encoding='ascii') as f:
        q.require(tuple(map(int,next(f).split()))==(621649,154594),'bad source ball')
        for line in f:
            a,b=line.split(':'); h=bytes(map(int,a.split())); w=tuple(map(int,b.split()))
            q.require(len(w)<=10 and all(0<=m<18 for m in w),'non-HTM word')
            x=bytes(range(54))
            for m in w: x=q.apply(x,moves[m])
            q.require(x==h and h in idx,'endpoint not reconstructed in K'); j=idx[h]
            q.require(j not in seeds and len(w)<dist[j],'not a strict shortcut'); seeds[j]=w
    return seeds


def propagate(dist,nexts,seeds):
    labels=dist.copy(); parent=array('i',[-1])*len(dist); queues=[array('I') for _ in range(max(dist)+1)]
    for j,w in seeds.items():
        if len(w)<labels[j]: labels[j]=len(w); parent[j]=j; queues[len(w)].append(j)
    for c,queue in enumerate(queues[:-1]):
        for j in queue:
            if labels[j]!=c: continue
            for i in range(6*j,6*j+6):
                t=nexts[i]
                if labels[t]>c+1:
                    labels[t]=c+1; parent[t]=j; queues[c+1].append(t)
    return labels,parent


def compress(dist,labels,parent,cap):
    roots=set()
    for j,d in enumerate(dist):
        if d<=cap or labels[j]>cap: continue
        p=j
        while parent[p]!=p:
            q.require(parent[p]>=0 and labels[parent[p]]+1==labels[p],'missing traceback'); p=parent[p]
        roots.add(p)
    return roots


def check_cert(data,idx,dist,nexts):
    # Text contains just face-turn words, never trusted vertex indices or labels.
    seeds={}
    for line in data.decode('ascii').splitlines():
        w=q.parse(line); q.require(w and all(m<18 for m in w),'not a physical face word')
        a=q.normalize(q.act(q.SYMBOLS,w)); q.require(a in idx,'certificate exits K')
        j=idx[a]; q.require(j not in seeds and len(w)<dist[j],'duplicate or non-improvement'); seeds[j]=w
    lab,_=propagate(dist,nexts,seeds)
    return lab


def main():
    ap=argparse.ArgumentParser(description=__doc__); ap.add_argument('--search',action='store_true')
    ap.add_argument('--use-table',type=Path,help='consume a previous radius-five finder output')
    ap.add_argument('--write-reference',action='store_true'); a=ap.parse_args()
    _,idx,dist,nexts=build_group()
    if not (a.search or a.use_table):
        data=gzip.decompress(CERT.read_bytes()); report=read_json(ROOT/'results'/'half_tail.json')
        q.require(hashlib.sha256(data).hexdigest()==report['certificate_text_sha256'],'checksum')
        lab=check_cert(data,idx,dist,nexts)
        q.require(dict(sorted(Counter(lab).items()))=={int(k):v for k,v in report['certificate_histogram'].items()},'histogram')
        print('VERIFIED:',len(lab),'states, maximum',max(lab)); return
    wordfile=a.use_table or BUILD/'half_tail5.txt'
    if not a.use_table:
        table='\n'.join(' '.join(map(str,q.normalize(q.act(q.SYMBOLS,(m,))))) for m in range(18))
        with wordfile.open('w',encoding='ascii') as f:
            subprocess.run([binary('half_tail'),'5'],input=table,text=True,stdout=f,check=True)
    seeds=build_seeds(idx,dist,wordfile); lab,parent=propagate(dist,nexts,seeds)
    roots=compress(dist,lab,parent,13)|compress(dist,lab,parent,14)|compress(dist,lab,parent,12)
    data=''.join(q.spell(seeds[j])+'\n' for j in sorted(roots)).encode('ascii')
    checked=check_cert(data,idx,dist,nexts)
    for cap in (12,13,14): q.require(sum(d<=cap for d in lab)==sum(d<=cap for d in checked),'compressed coverage differs')
    report={'subgroup_order':TARGET,'bfs_input_radius':5,'verified_excursion_endpoints':len(seeds),
            'all_seed_histogram':dict(sorted(Counter(lab).items())),
            'certified_uniform_finish':max(checked),'certificate_words':len(roots),
            'certificate_text_sha256':hashlib.sha256(data).hexdigest(),
            'certificate_histogram':dict(sorted(Counter(checked).items())),
            'not_yet_proved_at_13':[list(h) for h,i in idx.items() if checked[i]>13][:5],
            'global_diameter_proved':False}
    fn=CERT if a.write_reference else BUILD/CERT.name
    fn.write_bytes(gzip.compress(data,mtime=0));write_json((ROOT/'results' if a.write_reference else BUILD)/'half_tail.json',report)
    print('full',Counter(lab),'certificate',len(roots),'max',max(checked),flush=True)


if __name__=='__main__': main()
