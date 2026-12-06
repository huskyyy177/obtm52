"""Standalone audit of the short-word certificates. No imports from the producer."""
import argparse
import csv
import gzip
import hashlib
import io
import itertools
import json
import os
from pathlib import Path
import subprocess

ROOT=Path(__file__).resolve().parent
FULL=0xffffff
RL=0xff0000
CODES=(0,18,28,46,54,56)
CENTERS=((0,1,2,3),(16,17,18,19),(8,9,10,11),(4,5,6,7),(20,21,22,23),(12,13,14,15))
INNER_C=(((8,20,12,16),(9,21,13,17)),((1,15,5,9),(2,12,6,10)),
         ((2,19,4,21),(3,16,5,22)),((10,18,14,22),(11,19,15,23)),
         ((0,8,4,14),(3,11,7,13)),((1,20,7,18),(0,23,6,17)))
OUTER_E=(((0,1,2,3),(12,13,14,15)),((11,15,10,19),(23,3,22,7)),
         ((0,11,6,8),(12,23,18,20)),((4,5,6,7),(16,17,18,19)),
         ((1,20,5,21),(13,8,17,9)),((2,9,4,10),(14,21,16,22)))
INNER_E=((9,22,11,20),(2,16,6,12),(3,19,5,13),(8,23,10,21),(14,0,18,4),(7,15,1,17))


def demand(value, message):
    if not value:
        raise ValueError(message)


def permutation(cycles, power):
    p=list(range(24))
    for cycle in cycles:
        for i,j in enumerate(cycle):
            p[j]=cycle[(i+power)%4]
    demand(sorted(p)==list(range(24)), 'invalid move')
    return tuple(p)


def sign(p):
    return sum(a>b for a,b in itertools.combinations(p,2))&1


def transform(p):
    a,b,c=([0]*256 for _ in range(3))
    for i in range(1,256):
        j=i&(i-1); k=(i^j).bit_length()-1
        a[i]=a[j]|1<<p[k]; b[i]=b[j]|1<<p[k+8]; c[i]=c[j]|1<<p[k+16]
    return lambda x:a[x&255]|b[(x>>8)&255]|c[x>>16]


CP=[]; EP=[]
for m in range(36):
    f=m//3%6
    CP.append(permutation((CENTERS[f],)+(INNER_C[f] if m>=18 else ()),m%3+1))
    EP.append(permutation(OUTER_E[f]+((INNER_E[f],) if m>=18 else ()),m%3+1))
C=list(map(transform,CP)); E=list(map(transform,EP)); SIG=list(map(sign,EP))
FOUR=sorted(sum(1<<j for j in c) for c in itertools.combinations(range(7),4))
CODE={FOUR[i//2]<<16:i for i in CODES}


def normal(x, space=FULL):
    return min(x,x^space)


def good4():
    # Full 28-move stabilizing alphabet, not the producer's 23 representatives.
    alphabet=(*range(18),19,21,22,23,25,28,30,31,32,34)
    layer={(255,k,0,4095) for k in CODE}
    visited=set(layer); masks={k:set() for k in CODES}
    for depth,expected in enumerate((6,18,270,3654,45646)):
        demand(len(layer)==expected, 'wrong reverse layer')
        for b,c,p,h in layer:
            if b==255 and c in CODE and p==0: masks[CODE[c]].add(h)
        if depth!=4:
            following={(normal(C[m](b),65535),normal(C[m](c),RL),p^SIG[m],normal(E[m](h)))
                       for b,c,p,h in layer for m in alphabet}
            layer=following-visited; visited|=layer
    return masks


def check_negative(masks,report):
    pairs=report['missed_matching']
    demand(sorted(v for ab in pairs for v in ab)==list(range(24)) and all(len(ab)==2 for ab in pairs), 'bad matching')
    legal=set()
    for t in range(2048):
        lo=[ab[(t>>i)&1] for i,ab in enumerate(pairs)]
        hi=[ab[1-((t>>i)&1)] for i,ab in enumerate(pairs)]
        if sign(lo+hi)==0: legal.add(normal(sum(1<<i for i in lo)))
    demand(len(legal)==1024 and all(legal.isdisjoint(group) for group in masks.values()), 'not an obstructed endpoint')
    demand({str(k):len(ms) for k,ms in masks.items()}==report['good_masks_per_code'], 'bad good-mask totals')


def bitmap(rec, word_bytes, masks):
    demand(hashlib.sha256(word_bytes).hexdigest()==rec['words_sha256'], 'word hash mismatch')
    axes=rec['axes']; axis=rec['distinguished_axis']; a0=axes[axis]; b0=axes[(axis+1)%3]
    c0=rec['four_center_halves'][axis]; p0=rec['initial_wing_parity']
    demand(len(axes)==3 and all(m.bit_count()==8 and 0<m<=FULL for m in axes)
           and axes[0]|axes[1]|axes[2]==FULL, 'bad center partition')
    demand(c0.bit_count()==4 and (c0&a0)==c0 and p0 in (0,1), 'bad split/parity')
    pos=[i for i in range(24) if a0>>i&1]
    actual_rank=FOUR.index(sum(1<<j for j,i in enumerate(pos) if normal(c0,a0)>>i&1))
    demand(actual_rank==rec['split_rank'], 'split rank does not describe the certificate')
    rr=csv.reader(io.StringIO(word_bytes.decode('ascii')),delimiter='\t')
    demand(next(rr)==['axis']+['m'+str(i) for i in range(1,13)],'word header')
    seen=set(); hits=bytearray(1<<23); count=0
    for line in rr:
        ax,*word=map(int,line)
        demand(ax==axis and len(word)==12 and all(0<=m<36 for m in word),'invalid word')
        a,b,c,p=a0,b0,c0,p0
        # ep[new_position] = old_position, the inverse convention to producer.
        ep=list(range(24))
        for step in (0,1):
            if step:
                demand(a in (255,65280,RL),'unsolved axis')
                word={255:(24,35),65280:(18,29),RL:()}[a]
            for m in word:
                a,b,c,p=C[m](a),C[m](b),C[m](c),p^SIG[m]
                next_ep=ep.copy()
                for i,j in enumerate(EP[m]): next_ep[j]=ep[i]
                ep=next_ep
        demand(a==RL and normal(b,65535)==255 and p==0 and sign(ep)==p0,'invalid physical endpoint')
        code=CODE[normal(c,RL)]; sig=(code,tuple(ep)); count+=1
        if sig in seen: continue
        seen.add(sig); inverse=transform(ep)
        for h in masks[code]: hits[normal(inverse(h))]=1
    demand(count==sum(rec['words_per_axis']) and len(seen)==rec['distinct_code_transfer_pairs'], 'bad signature totals')
    demand(hits.count(1)==rec['coverage']['covered_cuts'], 'independent pullback disagrees')
    return hits


def audit(cases=None):
    refs=ROOT/'results'; work=ROOT/'build'/'audit'; work.mkdir(parents=True,exist_ok=True)
    exe=work/('audit_matching.exe' if os.name=='nt' else 'audit_matching')
    src=ROOT/'src'/'audit_matching.cpp'
    if not exe.exists() or src.stat().st_mtime_ns>exe.stat().st_mtime_ns:
        subprocess.run([os.environ.get('CXX','g++'),'-O3','-std=c++20','-Wall','-Wextra',src,'-o',exe],check=True)
    masks=good4(); check_negative(masks,json.loads((refs/'fixed_endpoint.json').read_text()))
    manifest=json.loads((refs/'families.json').read_text()); found=set(); out={}
    for rec in manifest:
        name=rec['id']
        if cases and name not in cases: continue
        demand(name==f"r{rec['row']}_a{rec['distinguished_axis']}_s{rec['split_rank']}" and name not in found,'bad certificate id')
        words=gzip.decompress((ROOT/'certificates'/(name+'.tsv.gz')).read_bytes())
        path=work/'coverage.bin'; path.write_bytes(bitmap(rec,words,masks))
        proc=subprocess.run([exe,path],check=True,capture_output=True,text=True)
        rounds=list(map(int,proc.stdout.split()))
        demand(rounds and rounds[0]==1352078-rec['coverage']['covered_cuts'] and rounds[-1]<1024, 'did not certify')
        found.add(name); out[name]=rounds
        print(f'{name}: independently replayed and certified {rounds}',flush=True)
    expected={'r0_a0_s7','r5_a0_s21'}|{f'r18846_a0_s{r}' for r in (7,9,27,29,31,34)}
    demand(found==(set(cases) if cases else expected), 'missing requested certificate')
    (work/'summary.json').write_text(json.dumps(out,indent=2)+'\n',encoding='ascii',newline='\n')
    return out


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('case',nargs='*',help='optional certificate ids; default checks the full suite')
    audit(ap.parse_args().case)
